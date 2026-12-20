"""Interactive editor for PhyRust partition files (MODEL, name = ranges)."""
import os
import re

from PySide6.QtWidgets import (
    QComboBox, QDialog, QFileDialog, QHBoxLayout, QHeaderView, QLabel,
    QMessageBox, QPushButton, QSpinBox, QTableWidget, QTableWidgetItem,
    QVBoxLayout,
)

from phyml_core.engines import ENGINES
from phyml_core.i18n import _t

_RANGE_RE = re.compile(r'^(\d+)(?:-(\d+)(?:\\(\d+))?)?$')


def expand_ranges(spec: str) -> list[int]:
    """Parse PhyRust / RAxML range expressions (`1-10`, `1-90\\3`, `5`) into 1-based sites."""
    sites: list[int] = []
    for raw in spec.split(','):
        token = raw.strip()
        if not token:
            continue
        m = _RANGE_RE.match(token)
        if not m:
            raise ValueError(f'Invalid range: {token}')
        start = int(m.group(1))
        end = int(m.group(2)) if m.group(2) else start
        step = int(m.group(3)) if m.group(3) else 1
        if start < 1 or end < start or step < 1:
            raise ValueError(f'Invalid range bounds: {token}')
        sites.extend(range(start, end + 1, step))
    if not sites:
        raise ValueError('Empty site range')
    return sites


def parse_partition_text(text: str) -> list[tuple[str, str, str]]:
    """Parse `MODEL, name = ranges` lines into `(model, name, ranges)` tuples."""
    rows: list[tuple[str, str, str]] = []
    for raw in text.splitlines():
        line = raw.split('#', 1)[0].strip()
        if not line:
            continue
        if ',' not in line or '=' not in line:
            continue
        model, rest = line.split(',', 1)
        name, ranges = rest.split('=', 1)
        rows.append((model.strip(), name.strip(), ranges.strip()))
    return rows


def format_partition_rows(rows: list[tuple[str, str, str]]) -> str:
    return '\n'.join(f'{m}, {n} = {r}' for m, n, r in rows) + ('\n' if rows else '')


def validate_partition_rows(rows: list[tuple[str, str, str]], seq_length: int = 0) -> tuple[bool, str]:
    """Return `(ok, message)` checking syntax, unique names, overlaps, and bounds."""
    if not rows:
        return False, 'No partitions defined'
    seen_names: set[str] = set()
    used_sites: set[int] = set()
    for idx, (model, name, ranges) in enumerate(rows, 1):
        if not model:
            return False, f'Row {idx}: missing model'
        if not name:
            return False, f'Row {idx}: missing partition name'
        if name in seen_names:
            return False, f'Duplicate partition name: {name}'
        seen_names.add(name)
        try:
            sites = expand_ranges(ranges)
        except ValueError as err:
            return False, f'{name}: {err}'
        if seq_length > 0 and max(sites) > seq_length:
            return False, f'{name}: site {max(sites)} exceeds length {seq_length}'
        overlap = used_sites.intersection(sites)
        if overlap:
            return False, f'{name}: overlaps site {min(overlap)}'
        used_sites.update(sites)
    return True, f'{len(rows)} partitions · {len(used_sites)} sites'


class PartitionDialog(QDialog):
    """GUI builder for PhyRust partition files with codon presets and live validation."""

    def __init__(self, path: str, datatype: str, seq_length: int = 0, parent=None):
        super().__init__(parent)
        self.setWindowTitle(_t('part_dlg_title'))
        self.resize(740, 440)
        self.source_path = path or ''
        self.saved_path = ''
        self.datatype = datatype if datatype in ('nt', 'aa') else 'nt'
        self._models = [m for m in ENGINES['phyrust'].models(self.datatype)
                        if m != 'PARTITIONED' and not m.startswith('UNREST') and '+PMSF' not in m]
        if 'AUTO-FULL' in self._models:
            self._models.remove('AUTO-FULL')
            self._models.insert(0, 'AUTO-FULL')

        layout = QVBoxLayout(self)

        top = QHBoxLayout()
        top.addWidget(QLabel(_t('part_length')))
        self.len_spin = QSpinBox()
        self.len_spin.setRange(0, 10_000_000)
        self.len_spin.setValue(seq_length if seq_length > 0 else 900)
        self.len_spin.valueChanged.connect(self._refresh_status)
        top.addWidget(self.len_spin)

        self.btn_codons3 = QPushButton(_t('part_preset_codons3'))
        self.btn_codons3.setVisible(self.datatype == 'nt')
        self.btn_codons3.clicked.connect(self._preset_codons3)
        top.addWidget(self.btn_codons3)

        self.btn_codons12_3 = QPushButton(_t('part_preset_codons12_3'))
        self.btn_codons12_3.setVisible(self.datatype == 'nt')
        self.btn_codons12_3.clicked.connect(self._preset_codons12_3)
        top.addWidget(self.btn_codons12_3)

        self.btn_half = QPushButton(_t('part_preset_half'))
        self.btn_half.clicked.connect(self._preset_half)
        top.addWidget(self.btn_half)
        top.addStretch(1)
        layout.addLayout(top)

        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels([
            _t('part_col_model'), _t('part_col_name'), _t('part_col_ranges'),
        ])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
        self.table.itemChanged.connect(self._refresh_status)
        layout.addWidget(self.table, 1)

        row_btns = QHBoxLayout()
        self.btn_add = QPushButton(_t('part_add'))
        self.btn_add.clicked.connect(lambda: self.add_row(self._default_model(), f'part{self.table.rowCount() + 1}', ''))
        self.btn_remove = QPushButton(_t('part_remove'))
        self.btn_remove.clicked.connect(self._remove_selected)
        self.status_label = QLabel('')
        self.btn_save = QPushButton(_t('part_save_use'))
        self.btn_save.clicked.connect(self._save)
        row_btns.addWidget(self.btn_add)
        row_btns.addWidget(self.btn_remove)
        row_btns.addWidget(self.status_label, 1)
        row_btns.addWidget(self.btn_save)
        layout.addLayout(row_btns)

        if self.source_path and os.path.isfile(self.source_path):
            try:
                text = open(self.source_path, encoding='utf-8').read()
                for m, n, r in parse_partition_text(text):
                    self.add_row(m, n, r)
            except OSError:
                pass
        if self.table.rowCount() == 0:
            self._preset_half()
        else:
            self._refresh_status()

    def _default_model(self) -> str:
        return 'AUTO-FULL' if 'AUTO-FULL' in self._models else (self._models[0] if self._models else 'GTR+G4')

    def add_row(self, model: str, name: str, ranges: str) -> None:
        r = self.table.rowCount()
        self.table.blockSignals(True)
        self.table.insertRow(r)
        combo = QComboBox()
        for m in self._models:
            combo.addItem(m, m)
        if model and combo.findData(model) < 0:
            combo.addItem(model, model)
        if model:
            combo.setCurrentIndex(combo.findData(model))
        combo.currentIndexChanged.connect(self._refresh_status)
        self.table.setCellWidget(r, 0, combo)
        self.table.setItem(r, 1, QTableWidgetItem(name))
        self.table.setItem(r, 2, QTableWidgetItem(ranges))
        self.table.blockSignals(False)
        self._refresh_status()

    def _clear_rows(self) -> None:
        self.table.blockSignals(True)
        self.table.setRowCount(0)
        self.table.blockSignals(False)

    def _preset_codons3(self) -> None:
        length = max(3, self.len_spin.value())
        m = self._default_model()
        self._clear_rows()
        self.add_row(m, 'codon1', f'1-{length}\\3')
        self.add_row(m, 'codon2', f'2-{length}\\3')
        self.add_row(m, 'codon3', f'3-{length}\\3')

    def _preset_codons12_3(self) -> None:
        length = max(3, self.len_spin.value())
        m = self._default_model()
        self._clear_rows()
        self.add_row(m, 'codon12', f'1-{length}\\3, 2-{length}\\3')
        self.add_row(m, 'codon3', f'3-{length}\\3')

    def _preset_half(self) -> None:
        length = max(2, self.len_spin.value())
        mid = length // 2
        m = self._default_model()
        self._clear_rows()
        self.add_row(m, 'part1', f'1-{mid}')
        self.add_row(m, 'part2', f'{mid + 1}-{length}')

    def _remove_selected(self) -> None:
        row = self.table.currentRow()
        if row >= 0:
            self.table.removeRow(row)
            self._refresh_status()

    def rows(self) -> list[tuple[str, str, str]]:
        out: list[tuple[str, str, str]] = []
        for r in range(self.table.rowCount()):
            combo = self.table.cellWidget(r, 0)
            model = combo.currentText().strip() if combo else ''
            name = (self.table.item(r, 1).text() if self.table.item(r, 1) else '').strip()
            ranges = (self.table.item(r, 2).text() if self.table.item(r, 2) else '').strip()
            out.append((model, name, ranges))
        return out

    def _refresh_status(self) -> None:
        ok, msg = validate_partition_rows(self.rows(), self.len_spin.value())
        self.btn_save.setEnabled(ok)
        self.status_label.setText(msg)
        self.status_label.setStyleSheet('color: #217346;' if ok else 'color: #c23b22;')

    def _save(self) -> None:
        ok, msg = validate_partition_rows(self.rows(), self.len_spin.value())
        if not ok:
            QMessageBox.warning(self, _t('part_dlg_title'), msg)
            return
        default = self.source_path or 'partitions.txt'
        out, _ = QFileDialog.getSaveFileName(
            self, _t('part_save_use'), default, 'Partition Files (*.txt *.part);;All Files (*)',
        )
        if not out:
            return
        try:
            with open(out, 'w', encoding='utf-8') as fh:
                fh.write(format_partition_rows(self.rows()))
            self.saved_path = out
            self.accept()
        except OSError as err:
            QMessageBox.warning(self, _t('part_dlg_title'), str(err))

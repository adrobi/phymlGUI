"""Virtual alignment grid. Cells are created only as the viewport needs them."""
from collections import Counter

from PySide6.QtCore import QAbstractTableModel, Qt
from PySide6.QtGui import QColor, QFontDatabase
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDialog, QFileDialog, QHBoxLayout,
                               QHeaderView, QLabel, QMessageBox, QPushButton, QSpinBox,
                               QTableView, QVBoxLayout)

from phyml_core import alignment, trimming
from phyml_core.i18n import _t

DNA = {'A': '#acf0c5', 'C': '#a7d6fa', 'G': '#ffe09c', 'T': '#ffaca6', 'U': '#ffaca6'}
PROTEIN = {aa: color for aas, color in [('AVILMFYW', '#a7d6fa'), ('RK', '#ffaca6'),
           ('DE', '#e7b6f4'), ('STNQ', '#acf0c5'), ('GP', '#ffe09c'), ('CH', '#9de6e8')]
           for aa in aas}


class AlignmentModel(QAbstractTableModel):
    def __init__(self, records):
        super().__init__()
        self.names = [r.id for r in records]
        self.seqs = [str(r.seq).upper().replace('.', '-') for r in records]
        self.length = max(map(len, self.seqs))
        self.aligned = len(set(map(len, self.seqs))) == 1
        self.cache = {}
        self.colors = DNA
        self.keep_mask = None

    def rowCount(self, parent=None):
        return len(self.seqs) + int(self.aligned)

    def columnCount(self, parent=None):
        return self.length

    def headerData(self, section, orientation, role):
        if role == Qt.DisplayRole:
            if orientation == Qt.Horizontal:
                return str(section + 1) if section == 0 or (section + 1) % 10 == 0 else ''
            return self.names[section] if section < len(self.names) else _t('consensus_short')

    def data(self, index, role):
        if not index.isValid():
            return None
        row, col = index.row(), index.column()
        if row == len(self.seqs):
            if col not in self.cache:
                base, count = Counter(s[col] for s in self.seqs).most_common(1)[0]
                self.cache[col] = base if 2 * count > len(self.seqs) else '?'
            letter = self.cache[col]
        else:
            letter = self.seqs[row][col:col+1]
        if role == Qt.DisplayRole:
            return letter
        if role == Qt.TextAlignmentRole:
            return Qt.AlignCenter
        if role == Qt.ToolTipRole:
            return f'{col + 1}  {letter}'
        if role == Qt.ForegroundRole:
            return QColor('#163345')
        if role == Qt.BackgroundRole:
            if self.keep_mask is not None and col < len(self.keep_mask) and not self.keep_mask[col]:
                return QColor('#f2d6d6')
            return QColor(self.colors.get(letter, '#e1e6eb' if letter == '-' else '#f7f9fa'))


class AlignmentDialog(QDialog):
    def __init__(self, path, datatype, parent):
        super().__init__(parent)
        self.resize(980, 560)
        self.setWindowTitle(_t('preview'))
        self.source_path = path
        self.trimmed_path = ''
        records = alignment.read_fasta(path)
        model = self.grid = AlignmentModel(records)
        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        layout.addLayout(controls)
        palette = QComboBox()
        palette.addItems([_t('dt_nt'), _t('dt_aa')])
        controls.addWidget(palette)
        controls.addWidget(QLabel(_t('site')))
        site = QSpinBox()
        site.setRange(1, max(1, model.length))
        controls.addWidget(site)
        controls.addStretch()
        controls.addWidget(QLabel(_t('consensus_line') if model.aligned else _t('unaligned')))

        self.trim_mode = QComboBox()
        self.trim_mode.addItem(_t('trim_mode_gappy'), 'gappy')
        self.trim_mode.addItem(_t('trim_mode_smart'), 'smart-gap')
        self.trim_mode.addItem(_t('trim_mode_strict'), 'strict')
        self.trim_gap = QSpinBox()
        self.trim_gap.setRange(0, 95)
        self.trim_gap.setSingleStep(5)
        self.trim_gap.setSuffix('%')
        self.trim_gap.setValue(50)
        self.trim_preview = QCheckBox(_t('trim_highlight'))
        self.trim_summary_label = QLabel('')
        self.trim_save_btn = QPushButton(_t('trim_save_use'))
        if model.aligned:
            trim_bar = QHBoxLayout()
            trim_bar.addWidget(QLabel(_t('trim_title')))
            trim_bar.addWidget(self.trim_mode)
            trim_bar.addWidget(self.trim_gap)
            trim_bar.addWidget(self.trim_preview)
            trim_bar.addWidget(self.trim_summary_label, 1)
            trim_bar.addWidget(self.trim_save_btn)
            layout.addLayout(trim_bar)
        ids = model.names
        changed = [f'{n} → {alignment.clean_id(n)}' for n in ids if n != alignment.clean_id(n)]
        collisions = alignment.find_collisions(ids)
        if collisions or changed:
            from PySide6.QtWidgets import QPlainTextEdit
            notes = QPlainTextEdit()
            notes.setReadOnly(True)
            notes.setMaximumHeight(80)
            notes.setPlainText('\n'.join([_t('duplicate_ids') + '  ' + ', '.join(group)
                                          for group in collisions.values()] + changed))
            layout.addWidget(notes)
        view = QTableView()
        view.setModel(model)
        view.setFont(QFontDatabase.systemFont(QFontDatabase.FixedFont))
        view.setShowGrid(False)
        header = view.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.Fixed)
        header.setMinimumSectionSize(15)
        header.setDefaultSectionSize(32 if model.length < 1000 else 48)
        view.verticalHeader().setMaximumWidth(260)
        view.verticalHeader().setDefaultSectionSize(24)
        layout.addWidget(view)
        def current_dt():
            return 'nt' if palette.currentIndex() == 0 else 'aa'

        def refresh_trim():
            if not model.aligned:
                return
            mode = self.trim_mode.currentData()
            self.trim_gap.setEnabled(mode != 'strict')
            mask = trimming.trim_mask(model.seqs, mode=mode, max_gap=self.trim_gap.value() / 100.0,
                                      datatype=current_dt())
            s = trimming.trim_summary(model.seqs, mask, datatype=current_dt())
            self.trim_summary_label.setText(_t('trim_stats').format(
                s['kept_sites'], s['total_sites'], s['gap_before'] * 100.0, s['gap_after'] * 100.0,
            ))
            self.trim_save_btn.setEnabled(s['kept_sites'] > 0 and s['removed_sites'] > 0)
            model.keep_mask = mask if self.trim_preview.isChecked() else None
            view.viewport().update()

        def save_trimmed():
            import os
            stem, ext = os.path.splitext(self.source_path)
            default_out = f'{stem}_trimmed{ext or ".fasta"}'
            out, _ = QFileDialog.getSaveFileName(self, _t('trim_save_use'), default_out,
                                                 'FASTA Files (*.fasta *.fas *.fa)')
            if not out:
                return
            try:
                trimming.trim_fasta(self.source_path, out, mode=self.trim_mode.currentData(),
                                    max_gap=self.trim_gap.value() / 100.0, datatype=current_dt())
                self.trimmed_path = out
                self.accept()
            except (OSError, ValueError, alignment.AlignmentError) as err:
                QMessageBox.warning(self, _t('trim_title'), str(err))

        def recolor():
            model.colors = DNA if palette.currentIndex() == 0 else PROTEIN
            refresh_trim()
            view.viewport().update()

        palette.currentIndexChanged.connect(recolor)
        self.trim_mode.currentIndexChanged.connect(refresh_trim)
        self.trim_gap.valueChanged.connect(refresh_trim)
        self.trim_preview.toggled.connect(refresh_trim)
        self.trim_save_btn.clicked.connect(save_trimmed)
        palette.setCurrentIndex(int(datatype == 'aa'))
        recolor()
        site.valueChanged.connect(lambda pos: view.scrollTo(model.index(0, pos-1), QTableView.PositionAtCenter))

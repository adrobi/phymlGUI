"""Virtual alignment grid. Cells are created only as the viewport needs them."""
from collections import Counter

from PySide6.QtCore import QAbstractTableModel, Qt
from PySide6.QtGui import QColor, QFontDatabase
from PySide6.QtWidgets import (QComboBox, QDialog, QHBoxLayout, QHeaderView, QLabel,
                               QSpinBox, QTableView, QVBoxLayout)

from phyml_core import alignment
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
            return QColor(self.colors.get(letter, '#e1e6eb' if letter == '-' else '#f7f9fa'))


class AlignmentDialog(QDialog):
    def __init__(self, path, datatype, parent):
        super().__init__(parent)
        self.resize(960, 520)
        self.setWindowTitle(_t('preview'))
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
        def recolor():
            model.colors = DNA if palette.currentIndex() == 0 else PROTEIN
            view.viewport().update()
        palette.currentIndexChanged.connect(recolor)
        palette.setCurrentIndex(int(datatype == 'aa'))
        recolor()
        site.valueChanged.connect(lambda pos: view.scrollTo(model.index(0, pos-1), QTableView.PositionAtCenter))

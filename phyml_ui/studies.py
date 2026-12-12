"""Project labels and notes belong to complete runs, including their batch files."""
from PySide6.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QPushButton, QComboBox,
                               QLineEdit, QTableWidget, QTableWidgetItem, QFileDialog,
                               QMessageBox, QPlainTextEdit, QHeaderView)
from phyml_core.history import display_input
from phyml_core.i18n import _t


class Studies(QDialog):
    def __init__(self, window):
        super().__init__(window)
        self.window_app = window
        self.setWindowTitle(_t('projects'))
        self.resize(960, 560)
        layout = QVBoxLayout(self)
        filters = QHBoxLayout()
        layout.addLayout(filters)
        self.project = QComboBox()
        self.search = QLineEdit()
        self.search.setPlaceholderText(_t('study_search'))
        filters.addWidget(self.project)
        filters.addWidget(self.search, 1)
        self.table = QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels([_t(k) for k in ('sum_col_ts', 'project', 'sum_col_file',
                                              'sum_col_engine', 'sum_col_status', 'notes')])
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        layout.addWidget(self.table)
        self.table.itemSelectionChanged.connect(self.selected)
        editor = QHBoxLayout()
        self.name = QLineEdit()
        self.name.setPlaceholderText(_t('project'))
        self.note = QPlainTextEdit()
        self.note.setPlaceholderText(_t('notes'))
        self.note.setMaximumHeight(85)
        editor.addWidget(self.name)
        editor.addWidget(self.note, 2)
        layout.addLayout(editor)
        actions = QHBoxLayout()
        layout.addLayout(actions)
        self.save = QPushButton(_t('study_save'))
        self.save.clicked.connect(self.save_run)
        self.export = QPushButton(_t('study_export'))
        self.export.clicked.connect(self.export_runs)
        self.open_btn = QPushButton(_t('study_open'))
        self.open_btn.clicked.connect(self.open_run)
        for button in (self.save, self.export, self.open_btn):
            actions.addWidget(button)
        self.table.cellDoubleClicked.connect(self.open_run)
        self.project.currentIndexChanged.connect(self.filter)
        self.search.textChanged.connect(self.filter)
        self.reload()

    def reload(self):
        old = self.project.currentData()
        self.records = self.window_app._history_records
        self.project.blockSignals(True)
        self.project.clear()
        self.project.addItem(_t('all_projects'), None)
        self.project.addItem(_t('no_project'), '')
        for name in sorted({str(r.get('project', '')) for r in self.records} - {''}):
            self.project.addItem(name, name)
        self.project.setCurrentIndex(max(0, self.project.findData(old)))
        self.project.blockSignals(False)
        self.table.setRowCount(len(self.records))
        for i, rec in enumerate(self.records):
            for j, value in enumerate((rec.get('ts', ''), rec.get('project', ''), display_input(rec),
                                       rec.get('engine', ''), f"{rec.get('ok',0)}/{rec.get('n',0)}",
                                       rec.get('notes', ''))):
                item = QTableWidgetItem(str(value))
                item.setToolTip(str(value))
                self.table.setItem(i, j, item)
        self.filter()

    def filter(self):
        self.table.clearSelection()
        query = self.search.text().strip().casefold()
        project = self.project.currentData()
        for i, rec in enumerate(self.records):
            content = ' '.join(self.table.item(i, j).text() for j in range(6))
            content += ' ' + str(rec.get('inputs', '')) + ' ' + str(rec.get('params', {}).get('model','') if isinstance(rec.get('params'), dict) else '')
            self.table.setRowHidden(i, (project is not None and rec.get('project', '') != project)
                                    or query not in content.casefold())
        self.selected()

    def rows(self):
        return sorted(idx.row() for idx in self.table.selectionModel().selectedRows()
                      if not self.table.isRowHidden(idx.row()))

    def selected(self):
        rows = self.rows()
        rec = self.records[rows[0]] if len(rows) == 1 else {}
        self.name.setText(str(rec.get('project', '')))
        self.note.setPlainText(str(rec.get('notes', '')))
        for widget in (self.name, self.note, self.save, self.open_btn):
            widget.setEnabled(len(rows) == 1)
        self.export.setEnabled(bool(rows))

    def open_run(self):
        rows = self.rows()
        if len(rows) == 1:
            self.window_app._open_history_entry(rows[0])
            self.accept()

    def save_run(self):
        i, = self.rows()
        try:
            self.window_app.history_store.annotate(i, self.records[i], self.name.text().strip(),
                                                   self.note.toPlainText())
        except OSError as exc:
            QMessageBox.warning(self, _t('projects'), str(exc))
        self.window_app._refresh_history()
        self.reload()

    def export_runs(self):
        path, _ = QFileDialog.getSaveFileName(self, _t('study_export'), 'runs.json', 'JSON (*.json)')
        if path:
            try:
                from phyml_core.settings import write_json_atomic
                write_json_atomic(path, [self.records[i] for i in self.rows()], indent=2)
            except OSError as exc:
                QMessageBox.warning(self, _t('projects'), str(exc))

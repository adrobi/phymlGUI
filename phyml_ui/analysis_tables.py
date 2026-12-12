"""Read-only, sortable views of saved runs and ModelFinder candidates."""

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QTableWidget, QTableWidgetItem
from phyml_core.i18n import _t


class AnalysisTable(QTableWidget):
    def __init__(self, keys):
        super().__init__(0, len(keys))
        self.keys = keys
        self.setHorizontalHeaderLabels([_t('sum_col_' + key) for key in keys])
        self.setEditTriggers(self.EditTrigger.NoEditTriggers)
        self.setSelectionBehavior(self.SelectionBehavior.SelectRows)
        self.setAlternatingRowColors(True)

    def fill(self, rows):
        self.setSortingEnabled(False)
        self.setRowCount(0)
        for i, row in enumerate(rows):
            self.insertRow(i)
            for j, key in enumerate(self.keys):
                value = row.get(key, '')
                if key in ('lnL', 'k', 'taxa', 'AIC', 'AICc', 'BIC') or key.startswith(('dA', 'dB', 'wA', 'wB')):
                    try:
                        value = float(value)
                    except (ValueError, TypeError):
                        pass
                item = QTableWidgetItem()
                item.setData(Qt.DisplayRole, value)
                if key.startswith(('dA', 'dB')) and value == 0:
                    font = item.font()
                    font.setBold(True)
                    item.setFont(font)
                item.setToolTip(str(value))
                self.setItem(i, j, item)
        self.resizeColumnsToContents()
        self.setSortingEnabled(True)
        if self.keys[0] == 'model':
            self.sortItems(self.keys.index('BIC'), Qt.AscendingOrder)


def history_rows(records):
    for record in records:
        files = record.get('files')
        if not isinstance(files, list):
            continue
        for entry in files:
            if isinstance(entry, dict) and isinstance(entry.get('stats'), dict):
                yield dict(entry['stats'], ts=record.get('ts'), engine=record.get('engine'),
                           project=record.get('project', ''),
                           file=entry.get('file'), status=entry.get('status'))

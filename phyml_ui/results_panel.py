import os

from PySide6.QtWidgets import (QWidget, QVBoxLayout, QProgressBar, QTabWidget, QLabel, QListWidget,
                             QTableWidget, QTableWidgetItem, QHeaderView, QToolButton)
from PySide6.QtCore import Signal

from phyml_core.i18n import _t
from phyml_ui.log_console import LogConsole
from phyml_ui.analysis_tables import AnalysisTable
from phyml_core.report import MODEL_KEYS

# queue marker per file status of the runner
_STATUS_MARKERS = {'pending': '…', 'running': '▶', 'ok': '✓', 'fail': '✗',
                   'cancelled': '⊘'}
_STATS_FIELDS = [('stats_field_model', 'model'), ('stats_field_taxa', 'taxa'),
                 ('stats_field_lnl', 'lnL'), ('stats_field_gamma', 'gamma'),
                 ('stats_field_tstv', 'tstv'), ('stats_field_time', 'time')]
_SUMMARY_COLS = ['file', 'status', 'model', 'taxa', 'lnL', 'gamma', 'tstv', 'time']


class ResultsPanel(QTabWidget):
    """The Log / Statistics / Summary / Queue tabs under the tree viewer."""

    retry_clicked = Signal()   # "retry the failed files" in the queue tab
    root_selected = Signal(dict)   # clicked candidate root edge in ML Rooting tab

    def __init__(self, parent=None):
        super().__init__(parent)
        self.log_console = LogConsole()
        self.addTab(self.log_console, _t("tab_log"))

        stats_tab = QWidget()
        stats_lay = QVBoxLayout(stats_tab)
        self.stats_file_label = QLabel("—")
        self.stats_table = QTableWidget(0, 2)
        self.stats_table.horizontalHeader().setVisible(False)
        self.stats_table.verticalHeader().setVisible(False)
        self.stats_table.setAlternatingRowColors(True)
        self.stats_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.stats_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        stats_lay.addWidget(self.stats_file_label)
        stats_lay.addWidget(self.stats_table)
        self.addTab(stats_tab, _t("tab_stats"))

        self.summary_table = QTableWidget(0, 8)
        self.summary_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.stats_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.summary_table.verticalHeader().setVisible(False)
        self.summary_table.setAlternatingRowColors(True)
        self.summary_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        for col in range(1, 8):
            self.summary_table.horizontalHeader().setSectionResizeMode(col, QHeaderView.ResizeToContents)
        self.addTab(self.summary_table, _t("tab_summary"))

        self.queue_tab = QWidget()
        queue_lay = QVBoxLayout(self.queue_tab)
        self.queue_list = QListWidget()
        self.queue_list.setAlternatingRowColors(True)
        self.retry_btn = QToolButton()
        self.retry_btn.setText(_t("btn_retry_failed"))
        self.retry_btn.setVisible(False)
        self.retry_btn.clicked.connect(self.retry_clicked)
        self.progress = QProgressBar()
        queue_lay.addWidget(self.progress)
        queue_lay.addWidget(self.queue_list, 1)
        queue_lay.addWidget(self.retry_btn)
        self.addTab(self.queue_tab, _t("tab_queue"))

        self.comparison = AnalysisTable(('ts', 'project', 'file', 'engine', 'status', 'model', 'taxa', 'lnL',
                                         'k', 'AIC', 'AICc', 'BIC', 'time'))
        self.models = AnalysisTable(MODEL_KEYS)
        self.addTab(self.comparison, _t('compare_runs'))
        self.addTab(self.models, 'ModelFinder')

        self.signal_tab = QWidget(self)
        self.signal_tab.hide()
        layout = QVBoxLayout(self.signal_tab)
        description = QLabel(_t('signal_hint'))
        description.setWordWrap(True)
        layout.addWidget(description)
        self.signals = AnalysisTable(('edge', 'length', 'sCF', 'sDF1', 'sDF2',
                                      'sCF_L', 'sDF1_L', 'sDF2_L',
                                      'gCF', 'gDF1', 'gDF2', 'gDFP', 'gN',
                                      'used', 'sampled', 'decisive', 'A', 'B', 'C', 'D'))
        layout.addWidget(self.signals)

        self.composition_tab, self.composition = self._make_diag_tab(
            'comp_hint', ('taxon', 'sites', 'chi2', 'df', 'p_value', 'status'))
        self.tests_tab, self.topology_tests = self._make_diag_tab(
            'tests_hint', ('rank', 'lnL', 'deltaL', 'p_KH', 'p_SH', 'p_AU', 'c_ELW'))
        self.roots_tab, self.roots = self._make_diag_tab(
            'roots_hint', ('edge', 'lnL', 'deltaL', 'root_prob', 'position', 'left_taxa', 'right_taxa'))
        self.roots.cellClicked.connect(self._emit_root_selected)
        self.roots.cellDoubleClicked.connect(self._emit_root_selected)

    def _emit_root_selected(self, row, _col):
        if not 0 <= row < self.roots.rowCount():
            return
        payload = {}
        for j, key in enumerate(self.roots.keys):
            item = self.roots.item(row, j)
            payload[key] = item.data(0) if item is not None else ''
        self.root_selected.emit(payload)

    def _make_diag_tab(self, hint_key, keys):
        tab = QWidget(self)
        tab.hide()
        lay = QVBoxLayout(tab)
        hint = QLabel(_t(hint_key))
        hint.setWordWrap(True)
        lay.addWidget(hint)
        table = AnalysisTable(keys)
        lay.addWidget(table)
        return tab, table

    def _sync_tab(self, tab, table, rows, label_key):
        table.fill(rows)
        index = self.indexOf(tab)
        if rows and index < 0:
            self.addTab(tab, _t(label_key))
        elif not rows and index >= 0:
            self.removeTab(index)

    def begin_run(self, files: list) -> None:
        """A run of files starts: empty log, a pending queue; a batch shows the queue."""
        self.show_stats(None)
        self.summary_table.setRowCount(0)
        self.progress.setRange(0, len(files))
        self.progress.setValue(0)
        self.log_console.clear()
        self.retry_btn.setVisible(False)
        self.setCurrentWidget(self.log_console)
        self.queue_list.clear()
        for f in files:
            self.queue_list.addItem(os.path.basename(f) + '  …')
        if len(files) > 1:
            self.setCurrentWidget(self.queue_tab)

    def set_file_status(self, name: str, status: str) -> None:
        marker = _STATUS_MARKERS.get(status, '?')
        for i in range(self.queue_list.count()):
            item = self.queue_list.item(i)
            if item.text().rsplit('  ', 1)[0] == name:
                item.setText(f'{name}  {marker}')
                if status in ('ok', 'fail', 'cancelled'):
                    self.progress.setValue(self.progress.value() + 1)
                return

    def show_result(self, result, rows: list) -> None:
        """The statistics of the last file that finished 'ok', and the summary rows."""
        done = [f for f in result.files if f.status == 'ok']
        self.show_stats(done[-1] if done else None)
        self.show_rows(rows)

    def show_stats(self, last):
        self.stats_table.setRowCount(0)
        self.stats_file_label.setText('—')
        self.models.fill([])
        signals = last.stats.get('signals', []) if last else []
        self._sync_tab(self.signal_tab, self.signals, signals, 'signal_tab')
        has_scfl = any('sCF_L' in r for r in signals)
        for key in ('sCF_L', 'sDF1_L', 'sDF2_L'):
            self.signals.setColumnHidden(self.signals.keys.index(key), not has_scfl)
        has_gcf = any('gCF' in r for r in signals)
        for key in ('gCF', 'gDF1', 'gDF2', 'gDFP', 'gN'):
            self.signals.setColumnHidden(self.signals.keys.index(key), not has_gcf)
        self._sync_tab(self.composition_tab, self.composition,
                       last.stats.get('composition', []) if last else [], 'comp_tab')
        self._sync_tab(self.tests_tab, self.topology_tests,
                       last.stats.get('topology_tests', []) if last else [], 'tests_tab')
        roots = last.stats.get('roots', []) if last else []
        self._sync_tab(self.roots_tab, self.roots, roots, 'roots_tab')
        if roots:
            self.roots.sortItems(self.roots.keys.index('deltaL'))
        criterion = last.stats.get('criterion') if last else None
        tab_name = 'PhyRust · ' + criterion if criterion else 'ModelFinder'
        if last and last.stats.get('selection_basis') == 'full-search':
            tab_name = 'PhyRust · ' + (criterion or _t('phyrust_by_part')) + ' · ' + _t('phyrust_full_search')
        elif last and last.stats.get('selection_basis') == 'guide-tree':
            tab_name = 'PhyRust · ' + (criterion or _t('phyrust_by_part')) + ' · ' + _t('phyrust_guide_tree')
        elif last and last.stats.get('selection_basis') == 'fixed-NJ':
            tab_name = 'PhyRust · ' + (criterion or _t('phyrust_by_part')) + ' · ' + _t('phyrust_nj')
        self.setTabText(self.indexOf(self.models), tab_name)
        if last:
            self.models.fill(last.stats.get('models', []))
            self.stats_file_label.setText(_t("stats_field_file") + ': ' + os.path.basename(last.file))
            fields = _STATS_FIELDS + [('sum_col_' + key, key) for key in ('k', 'AIC', 'AICc', 'BIC')
                                      if last.stats.get(key)]
            if criterion in ('AIC', 'AICc', 'BIC'):
                self.models.sortItems(self.models.keys.index(criterion))
            if last.stats.get('starts'):
                fields.extend([('phyrust_starts', 'starts'), ('phyrust_search', 'search'),
                               ('phyrust_scores', 'start_lnL')])
            if last.stats.get('guided') == 'true':
                fields.extend([('phyrust_limit', 'max_starts'), ('phyrust_unique', 'unique_topologies'),
                               ('phyrust_medoid', 'medoid_rank')])
            if last.stats.get('mixture'):
                fields.append(('phyrust_mixture', 'mixture'))
            if last.stats.get('pmsf') == 'true':
                fields.append(('phyrust_pmsf', 'pmsf'))
            if last.stats.get('merged_partitions'):
                fields.append(('phyrust_merged_parts', 'merged_partitions'))
            if last.stats.get('gcf_loci'):
                fields.append(('phyrust_gcf_loci', 'gcf_loci'))
            if last.stats.get('asr_nodes'):
                fields.append(('phyrust_asr_nodes', 'asr_nodes'))
            if last.stats.get('ufboot_trees'):
                fields.extend([('phyrust_ufb_trees', 'ufboot_trees'),
                               ('phyrust_ufb_corr', 'ufboot_corr')])
            if last.stats.get('evaluated_tree') == 'true':
                fields.append(('phyrust_evaluated', 'evaluated_tree'))
            if last.stats.get('tested_trees'):
                fields.append(('phyrust_tested_trees', 'tested_trees'))
            if last.stats.get('pinv'):
                fields.append(('stats_field_pinv', 'pinv'))
            if last.stats.get('freerate'):
                fields.append(('phyrust_freerate', 'freerate'))
            if last.stats.get('composition_failed') is not None and last.stats.get('composition_failed') != '':
                fields.append(('phyrust_comp_failed', 'composition_failed'))
            if last.stats.get('rooted') == 'true':
                fields.extend([('phyrust_root_edge', 'root_edge'),
                               ('phyrust_root_prob', 'root_prob')])
            labels = {'partition': 'phyrust_part_result', 'partition_rate': 'phyrust_part_rate',
                      'criterion': 'phyrust_criterion', 'gamma': 'stats_field_gamma',
                      'freerate': 'phyrust_freerate', 'pinv': 'stats_field_pinv'}
            if last.stats.get('model') == 'PARTITIONED':
                fields.extend((labels[k.split('.')[0]], k) for k in sorted(last.stats)
                              if '.' in k and k.split('.')[0] in labels)
            self.stats_table.setRowCount(len(fields))
            for i, (key, col) in enumerate(fields):
                label = _t(key) + (' · ' + col.split('.', 1)[1] if '.' in col else '')
                self.stats_table.setItem(i, 0, QTableWidgetItem(label))
                self.stats_table.setItem(i, 1, QTableWidgetItem((last.stats or {}).get(col) or 'n/a'))

    def show_rows(self, rows):
        self.summary_table.setColumnCount(len(_SUMMARY_COLS))
        self.summary_table.setHorizontalHeaderLabels([_t("sum_col_" + c.lower()) for c in _SUMMARY_COLS])
        self.summary_table.setRowCount(len(rows))
        for i, r in enumerate(rows):
            for j, c in enumerate(_SUMMARY_COLS):
                self.summary_table.setItem(i, j, QTableWidgetItem(r.get(c) or ''))

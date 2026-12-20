from typing import Optional

from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QFormLayout,
                             QComboBox, QLineEdit, QCheckBox, QGroupBox, QLabel, QFileDialog, QPushButton)
from PySide6.QtCore import Signal

from phyml_core.engines.base import Engine
from phyml_core.i18n import _t

# params() keys, in the order the settings file has always listed them
_COMBOS = ('datatype', 'model', 'support_method')
_TEXTS = ('tstv', 'pinv', 'classes', 'gamma')


def set_combo_by_data(combo, data_val):
    """Select the item whose data is data_val; an unknown value leaves the combo alone."""
    idx = combo.findData(data_val)
    if idx >= 0: combo.setCurrentIndex(idx)


class ParamsPanel(QWidget):
    """The model, evolution and tree-search groups, shown as and read back from a params
    dict: the PRESET_KEYS without 'engine', plus 'use_mpi' and 'mpi_np'.

    changed is emitted once for every edit, and once for a whole set_params / set_engine.
    """

    changed = Signal()

    def __init__(self, default_np: int = 1, parent=None):
        super().__init__(parent)
        self._engine: Optional[Engine] = None
        self._quiet = 0   # > 0 while fields are filled programmatically: no changed per field
        pv = QVBoxLayout(self)
        pv.setContentsMargins(0, 0, 4, 0)
        pv.setSpacing(10)

        gb_model = QGroupBox(_t("tab_model"))
        form_basic = QFormLayout(gb_model)
        self.chk_use_mpi = QCheckBox(_t("lbl_use_mpi"))
        self.le_mpi_np = QLineEdit(str(default_np))
        self.le_mpi_np.setFixedWidth(50)
        mpi_hbox = QHBoxLayout(); mpi_hbox.addWidget(self.chk_use_mpi)
        self.thread_label = QLabel(_t("lbl_mpi_np")); mpi_hbox.addWidget(self.thread_label); mpi_hbox.addWidget(self.le_mpi_np)
        mpi_hbox.addStretch()
        self.mode_label = QLabel(_t("mode_mpi"))
        form_basic.addRow(self.mode_label, mpi_hbox)

        self.cb_datatype = QComboBox()
        self.cb_datatype.addItem(_t("dt_nt"), "nt")
        self.cb_datatype.addItem(_t("dt_aa"), "aa")
        form_basic.addRow(_t("lbl_dt"), self.cb_datatype)

        self.cb_model = QComboBox()
        form_basic.addRow(_t("lbl_model"), self.cb_model)

        self.cb_support_method = QComboBox()
        self.cb_support_method.addItem(_t("supp_boot"), "bootstrap")
        self.cb_support_method.addItem(_t("supp_alrt1"), "-1"); self.cb_support_method.addItem(_t("supp_alrt2"), "-2")
        self.cb_support_method.addItem(_t("supp_alrt4"), "-4"); self.cb_support_method.addItem(_t("supp_none"), "0")
        form_basic.addRow(_t("lbl_supp"), self.cb_support_method)

        self.le_bootstrap_replicates = QLineEdit("100")
        form_basic.addRow(_t("lbl_boot"), self.le_bootstrap_replicates)
        self.method_labels = [(form_basic.labelForField(field), key) for field, key in (
            (self.cb_model, 'lbl_model'), (self.cb_datatype, 'lbl_dt'), (self.cb_support_method, 'lbl_supp'))]
        pv.addWidget(gb_model)
        self.raxml_box = QGroupBox('RAxML-NG')
        form = QFormLayout(self.raxml_box)
        self.rx = {}
        for key, values in [('raxml_start', ['auto', 'pars', 'rand']),
                            ('raxml_search', ['adaptive', 'classic']),
                            ('raxml_metric', ['fbp', 'tbe'])]:
            combo = self.rx[key] = QComboBox()
            for value in values:
                combo.addItem(_t('rx_' + value), value)
            combo.currentIndexChanged.connect(self._field_changed)
            form.addRow(_t(key), combo)
        for key, default in [('raxml_count', '1'), ('raxml_seed', '')]:
            field = self.rx[key] = QLineEdit(default)
            field.textChanged.connect(self._field_changed)
            form.addRow(_t(key), field)
        self.rx['raxml_seed'].setPlaceholderText(_t('rx_auto'))
        self.rx['raxml_start'].currentIndexChanged.connect(self._toggle_bootstrap_input)
        self.raxml_box.hide()
        pv.addWidget(self.raxml_box)

        self.pr_box = QGroupBox('PhyRust')
        pr_form = QFormLayout(self.pr_box)
        self.pr_search = QComboBox()
        self.pr_search.addItem('NNI', 'NNI')
        self.pr_search.addItem('NNI + SPR', 'SPR')
        self.pr_search.addItem(_t('phyrust_guided'), 'GUIDED')
        self.cb_model.currentIndexChanged.connect(self._guided_available)
        self.pr_starts = QComboBox()
        for i in range(1, 17):
            self.pr_starts.addItem(str(i), str(i))
        pr_form.addRow(_t('phyrust_search'), self.pr_search)
        pr_form.addRow(_t('phyrust_starts'), self.pr_starts)
        for combo in (self.pr_search, self.pr_starts):
            combo.currentIndexChanged.connect(self._field_changed)
        self.pr_file = QLineEdit()
        self.pr_file.setPlaceholderText(_t('phyrust_parts'))
        self.pr_file.textChanged.connect(self._field_changed)
        browse = QPushButton('…')
        browse.clicked.connect(self._pick_partitions)
        edit_btn = QPushButton(_t('phyrust_parts_edit'))
        edit_btn.clicked.connect(self._edit_partitions)
        self.pr_row = QWidget()
        layout = QHBoxLayout(self.pr_row)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.pr_file)
        layout.addWidget(browse)
        layout.addWidget(edit_btn)
        pr_form.addRow(self.pr_row)
        self.pr_row.hide()
        self.pr_proportional = QCheckBox(_t('phyrust_proportional'))
        self.pr_proportional.toggled.connect(self._field_changed)
        pr_form.addRow(self.pr_proportional)
        self.pr_proportional.hide()
        self.pr_merge = QCheckBox(_t('phyrust_merge'))
        self.pr_merge.toggled.connect(self._field_changed)
        pr_form.addRow(self.pr_merge)
        self.pr_merge.hide()
        self.pr_gcf = QCheckBox(_t('phyrust_gcf'))
        self.pr_gcf.toggled.connect(self._field_changed)
        pr_form.addRow(self.pr_gcf)
        self.pr_gcf.hide()
        self.pr_scfl = QCheckBox(_t('phyrust_scfl'))
        self.pr_scfl.toggled.connect(self._field_changed)
        pr_form.addRow(self.pr_scfl)
        self.pr_asr = QCheckBox(_t('phyrust_asr'))
        self.pr_asr.toggled.connect(self._field_changed)
        pr_form.addRow(self.pr_asr)
        self.pr_seed = QLineEdit()
        self.pr_seed.setPlaceholderText(_t('phyrust_seed_ph'))
        self.pr_seed.textChanged.connect(self._field_changed)
        pr_form.addRow(_t('phyrust_seed'), self.pr_seed)
        self.pr_matrix = QLineEdit()
        self.pr_matrix.setPlaceholderText(_t('phyrust_matrix'))
        self.pr_matrix.textChanged.connect(self._field_changed)
        mat_btn = QPushButton('…')
        mat_btn.clicked.connect(self._pick_matrix)
        self.pr_matrix_row = QWidget()
        mat_lay = QHBoxLayout(self.pr_matrix_row)
        mat_lay.setContentsMargins(0, 0, 0, 0)
        mat_lay.addWidget(self.pr_matrix)
        mat_lay.addWidget(mat_btn)
        pr_form.addRow(self.pr_matrix_row)
        self.pr_matrix_row.hide()
        self.pr_tree = QLineEdit()
        self.pr_tree.setPlaceholderText(_t('phyrust_tree'))
        self.pr_tree.textChanged.connect(self._field_changed)
        tree_btn = QPushButton('…')
        tree_btn.clicked.connect(self._pick_tree)
        self.pr_tree_row = QWidget()
        tr_lay = QHBoxLayout(self.pr_tree_row)
        tr_lay.setContentsMargins(0, 0, 0, 0)
        tr_lay.addWidget(self.pr_tree)
        tr_lay.addWidget(tree_btn)
        pr_form.addRow(self.pr_tree_row)
        self.pr_evaluate = QCheckBox(_t('phyrust_evaluate'))
        self.pr_evaluate.toggled.connect(self._field_changed)
        pr_form.addRow(self.pr_evaluate)
        self.pr_test_trees = QLineEdit()
        self.pr_test_trees.setPlaceholderText(_t('phyrust_test_trees'))
        self.pr_test_trees.textChanged.connect(self._field_changed)
        tt_btn = QPushButton('…')
        tt_btn.clicked.connect(self._pick_test_trees)
        self.pr_test_trees_row = QWidget()
        tt_lay = QHBoxLayout(self.pr_test_trees_row)
        tt_lay.setContentsMargins(0, 0, 0, 0)
        tt_lay.addWidget(self.pr_test_trees)
        tt_lay.addWidget(tt_btn)
        pr_form.addRow(self.pr_test_trees_row)
        self.cb_model.currentIndexChanged.connect(self._toggle_phyrust_partition_controls)
        self.pr_box.hide()
        pv.addWidget(self.pr_box)
        gb_evo = QGroupBox(_t("tab_evo"))
        form_model = QFormLayout(gb_evo)
        self.cb_freq = QComboBox()
        self.cb_freq.addItem(_t("freq_def"), "default"); self.cb_freq.addItem(_t("freq_emp"), "e"); self.cb_freq.addItem(_t("freq_ml"), "m")
        form_model.addRow(_t("lbl_freq"), self.cb_freq)
        self.le_tstv = QLineEdit("e"); form_model.addRow(_t("lbl_tstv"), self.le_tstv)
        self.le_pinv = QLineEdit("0.0"); form_model.addRow(_t("lbl_pinv"), self.le_pinv)
        self.le_classes = QLineEdit("4"); form_model.addRow(_t("lbl_classes"), self.le_classes)
        self.le_gamma = QLineEdit("e"); form_model.addRow(_t("lbl_gamma"), self.le_gamma)
        self.phyml_groups = [gb_evo]
        pv.addWidget(gb_evo)

        gb_search = QGroupBox(_t("tab_search"))
        form_tree = QFormLayout(gb_search)
        self.cb_search = QComboBox()
        self.cb_search.addItem(_t("search_nni"), "NNI"); self.cb_search.addItem(_t("search_spr"), "SPR"); self.cb_search.addItem(_t("search_best"), "BEST")
        form_tree.addRow(_t("lbl_search"), self.cb_search)
        self.cb_optimize = QComboBox()
        self.cb_optimize.addItem(_t("opt_tlr"), "tlr"); self.cb_optimize.addItem(_t("opt_tl"), "tl"); self.cb_optimize.addItem(_t("opt_lr"), "lr")
        self.cb_optimize.addItem(_t("opt_l"), "l"); self.cb_optimize.addItem(_t("opt_r"), "r"); self.cb_optimize.addItem(_t("opt_n"), "n")
        form_tree.addRow(_t("lbl_opt"), self.cb_optimize)
        self.chk_parsimony = QCheckBox(_t("chk_pars"))
        form_tree.addRow(self.chk_parsimony)
        self.phyml_groups.append(gb_search)
        pv.addWidget(gb_search)
        for layout in (form_basic, form_model, form_tree, form):
            layout.setRowWrapPolicy(QFormLayout.WrapLongRows)
        pv.addStretch(1)

        self.cb_datatype.currentIndexChanged.connect(self._datatype_changed)
        self.cb_support_method.currentIndexChanged.connect(self._toggle_bootstrap_input)
        for combo in (self.cb_model, self.cb_support_method, self.cb_freq,
                      self.cb_search, self.cb_optimize):
            combo.currentIndexChanged.connect(self._field_changed)
        for edit in (self.le_mpi_np, self.le_bootstrap_replicates, self.le_tstv,
                     self.le_pinv, self.le_classes, self.le_gamma):
            edit.textChanged.connect(self._field_changed)
        for check in (self.chk_use_mpi, self.chk_parsimony):
            check.toggled.connect(self._field_changed)

    # ---------- public ----------

    def set_engine(self, engine: Engine) -> None:
        """Show the model list of engine for the current data type."""
        self._engine = engine
        self._quiet += 1
        try:
            phy = engine.key == 'phyml'
            self.pr_box.setVisible(engine.key == 'phyrust')
            self.cb_datatype.setEnabled(True)
            self.raxml_box.setVisible(engine.key == 'raxml')
            for group in self.phyml_groups:
                group.setVisible(phy)
            self.chk_use_mpi.setVisible(phy)
            self.mode_label.setText(_t('mode_mpi' if phy else 'threads'))
            self.thread_label.setVisible(phy)
            for label, key in self.method_labels:
                label.setText(_t(key) if phy else _t(key).split(' (-')[0])
            old = self.cb_support_method.currentData()
            self.cb_support_method.clear()
            self.cb_support_method.addItem('UFBoot' if engine.key == 'iqtree' else _t('supp_boot'), 'bootstrap')
            if phy:
                for n in ('1', '2', '4'):
                    self.cb_support_method.addItem(_t('supp_alrt' + n), '-' + n)
            elif engine.key == 'iqtree':
                self.cb_support_method.addItem('SH-aLRT (1000)', '-4')
                self.cb_support_method.addItem('SH-aLRT (1000) + UFBoot', 'both')
            elif engine.key == 'phyrust':
                self.cb_support_method.addItem(_t('supp_ufb'), 'ufb')
                self.cb_support_method.addItem(_t('supp_shalrt_ufb'), 'sh-alrt+ufb')
                self.cb_support_method.addItem(_t('supp_tbe'), 'tbe')
                self.cb_support_method.addItem('SH-aLRT (1000)', 'sh-alrt')
                self.cb_support_method.addItem(_t('supp_abayes'), 'abayes')
            self.cb_support_method.addItem(_t('supp_none'), '0')
            set_combo_by_data(self.cb_support_method, old)
            self._refill_models()
        finally:
            self._quiet -= 1
        self.changed.emit()

    def params(self) -> dict:
        p = {key: self._combo(key).currentData() for key in _COMBOS}
        p['bootstrap_replicates'] = self.le_bootstrap_replicates.text()
        p['use_mpi'] = self.chk_use_mpi.isChecked()
        p['mpi_np'] = self.le_mpi_np.text()
        p['freq'] = self.cb_freq.currentData()
        p.update({key: self._edit(key).text() for key in _TEXTS})
        p['search'] = self.cb_search.currentData()
        p['optimize'] = self.cb_optimize.currentData()
        p['parsimony'] = self.chk_parsimony.isChecked()
        if self._engine and self._engine.key == 'raxml':
            p.update({k: w.currentData() if isinstance(w, QComboBox) else w.text() for k, w in self.rx.items()})
        if self._engine and self._engine.key == 'phyrust':
            if p['model'] == 'PARTITIONED':
                p['phyrust_partitions'] = self.pr_file.text().strip()
                p['phyrust_proportional'] = self.pr_proportional.isChecked()
                p['phyrust_merge'] = self.pr_merge.isChecked()
                p['phyrust_gcf'] = self.pr_gcf.isChecked()
            if p['model'].split('+', 1)[0] == 'CUSTOM':
                p['phyrust_matrix'] = self.pr_matrix.text().strip()
            if self.pr_seed.text().strip():
                p['phyrust_seed'] = self.pr_seed.text().strip()
            if self.pr_tree.text().strip():
                p['phyrust_tree'] = self.pr_tree.text().strip()
                p['phyrust_evaluate'] = self.pr_evaluate.isChecked()
            if self.pr_test_trees.text().strip():
                p['phyrust_test_trees'] = self.pr_test_trees.text().strip()
            p.update(phyrust_search=self.pr_search.currentData(),
                     phyrust_starts=self.pr_starts.currentData(),
                     phyrust_scfl=self.pr_scfl.isChecked(),
                     phyrust_asr=self.pr_asr.isChecked())
        return p

    def set_params(self, params: dict) -> None:
        """Show the keys of params() that params has; changed is emitted once, at the end."""
        self._quiet += 1
        try:
            if 'datatype' in params:
                set_combo_by_data(self.cb_datatype, params['datatype'])
                self._refill_models()   # the old type's list would not hold the model
            for key in ('model', 'freq', 'support_method', 'search', 'optimize'):
                if key in params:
                    value = params[key]
                    if key == 'support_method' and self._engine.key == 'iqtree' and value in ('-1', '-2'):
                        value = '-4'
                    set_combo_by_data(self._combo(key), value)
            for key in ('bootstrap_replicates', 'mpi_np', *_TEXTS):
                if key in params:
                    self._edit(key).setText(params[key])
            if 'phyrust_partitions' in params or params.get('model') == 'PARTITIONED':
                self.pr_file.setText(params.get('phyrust_partitions', ''))
            if 'phyrust_proportional' in params:
                self.pr_proportional.setChecked(bool(params['phyrust_proportional']))
            if 'phyrust_merge' in params:
                self.pr_merge.setChecked(bool(params['phyrust_merge']))
            if 'phyrust_gcf' in params:
                self.pr_gcf.setChecked(bool(params['phyrust_gcf']))
            if 'phyrust_scfl' in params:
                self.pr_scfl.setChecked(bool(params['phyrust_scfl']))
            if 'phyrust_asr' in params:
                self.pr_asr.setChecked(bool(params['phyrust_asr']))
            if 'phyrust_seed' in params:
                self.pr_seed.setText(str(params.get('phyrust_seed', '')))
            if 'phyrust_matrix' in params or str(params.get('model', '')).startswith('CUSTOM'):
                self.pr_matrix.setText(str(params.get('phyrust_matrix', '')))
            if 'phyrust_tree' in params:
                self.pr_tree.setText(str(params.get('phyrust_tree', '')))
            if 'phyrust_evaluate' in params:
                self.pr_evaluate.setChecked(bool(params['phyrust_evaluate']))
            if 'phyrust_test_trees' in params:
                self.pr_test_trees.setText(str(params.get('phyrust_test_trees', '')))
            for key, combo in [('phyrust_starts', self.pr_starts), ('phyrust_search', self.pr_search)]:
                if key in params:
                    set_combo_by_data(combo, str(params[key]))
            for key, widget in self.rx.items():
                if key in params:
                    if isinstance(widget, QComboBox):
                        set_combo_by_data(widget, params[key])
                    else:
                        widget.setText(str(params[key]))
            if 'use_mpi' in params:
                self.chk_use_mpi.setChecked(params['use_mpi'])
            if 'parsimony' in params:
                self.chk_parsimony.setChecked(params['parsimony'])
            self._toggle_bootstrap_input()
        finally:
            self._quiet -= 1
        self.changed.emit()

    # ---------- internals ----------

    def _toggle_phyrust_partition_controls(self):
        model = str(self.cb_model.currentData() or '')
        is_part = model == 'PARTITIONED'
        self.pr_row.setVisible(is_part)
        self.pr_proportional.setVisible(is_part)
        self.pr_merge.setVisible(is_part)
        self.pr_gcf.setVisible(is_part)
        self.pr_matrix_row.setVisible(model.split('+', 1)[0] == 'CUSTOM')

    def _guided_available(self):
        model = self.cb_model.currentData()
        if not model:
            return
        enabled = (self.cb_datatype.currentData() == 'aa' and model != 'PARTITIONED'
                   and not model.startswith('AUTO-'))
        index = self.pr_search.findData('GUIDED')
        self.pr_search.model().item(index).setEnabled(enabled)
        if not enabled and self.pr_search.currentIndex() == index:
            self.pr_search.setCurrentIndex(self.pr_search.findData('SPR'))

    def _pick_partitions(self):
        path, _ = QFileDialog.getOpenFileName(self, _t('phyrust_parts'), self.pr_file.text())
        if path:
            self.pr_file.setText(path)

    def _pick_matrix(self):
        path, _ = QFileDialog.getOpenFileName(self, _t('phyrust_matrix'), self.pr_matrix.text())
        if path:
            self.pr_matrix.setText(path)

    def _pick_tree(self):
        path, _ = QFileDialog.getOpenFileName(self, _t('phyrust_tree'), self.pr_tree.text())
        if path:
            self.pr_tree.setText(path)

    def _pick_test_trees(self):
        path, _ = QFileDialog.getOpenFileName(self, _t('phyrust_test_trees'), self.pr_test_trees.text())
        if path:
            self.pr_test_trees.setText(path)

    def _edit_partitions(self):
        from phyml_ui.partition_dialog import PartitionDialog
        dlg = PartitionDialog(self.pr_file.text().strip(), self.cb_datatype.currentData() or 'nt', 0, self)
        if dlg.exec() and dlg.saved_path:
            self.pr_file.setText(dlg.saved_path)

    def _combo(self, key):
        return getattr(self, 'cb_' + key)

    def _edit(self, key):
        return getattr(self, 'le_' + key)

    def _refill_models(self):
        self.cb_model.clear()
        if self._engine is not None:
            for m in self._engine.models(self.cb_datatype.currentData()):
                self.cb_model.addItem(m, m)

    def _datatype_changed(self):
        self._quiet += 1
        try:
            self._refill_models()
        finally:
            self._quiet -= 1
        self._field_changed()

    def _toggle_bootstrap_input(self):
        is_bootstrap = self.cb_support_method.currentData() in ("bootstrap", "both", "tbe", "ufb", "sh-alrt+ufb")
        self.le_bootstrap_replicates.setEnabled(is_bootstrap)
        self.rx['raxml_metric'].setEnabled(is_bootstrap)
        self.rx['raxml_count'].setEnabled(self.rx['raxml_start'].currentData() != 'auto')

    def _field_changed(self, *args):
        if not self._quiet:
            self.changed.emit()

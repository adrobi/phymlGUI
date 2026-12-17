from phyml_ui.settings_dialog import SettingsDialog


def test_select_phyrust_and_switch_back(window, qtbot):
    settings = SettingsDialog(window)
    qtbot.addWidget(settings)
    combo = settings.engine_combo
    combo.setCurrentIndex(combo.findData('phyrust'))
    settings.phyrust_edit.setText('test-path')
    settings.accept()
    config = window.get_current_config()
    assert config['engine'] == 'phyrust' and config['phyrust_path'] == 'test-path'
    assert config['model'] == 'JC69' and config['datatype'] == 'nt'
    assert window.params.cb_datatype.isEnabled()
    window.engine_setting = 'phyml'
    window.update_models()
    assert window.params.cb_datatype.isEnabled()


def test_signal_rows_follow_last_result(qtbot):
    from types import SimpleNamespace
    from phyml_ui.results_panel import ResultsPanel
    panel = ResultsPanel()
    qtbot.addWidget(panel)
    assert panel.signal_tab.parent() is panel and panel.signal_tab.isHidden()
    row = dict(edge=4, sCF=75., sDF1=25., sDF2=0., used=1, sampled=1, decisive=4)
    panel.show_stats(SimpleNamespace(file='a.fa', stats={'signals':[row], 'pinv':'0.2'}))
    assert panel.signals.rowCount() == 1
    panel.setCurrentWidget(panel.signal_tab)
    panel.show()
    assert panel.signals.isVisible()
    assert panel.signals.item(0, panel.signals.keys.index('sCF')).text() == '75'
    assert any(panel.stats_table.item(i,1).text() == '0.2' for i in range(panel.stats_table.rowCount()))
    panel.show_stats(None)
    assert panel.signals.rowCount() == 0


def test_conflict_overlay_follows_unrooted_splits(qtbot):
    from io import StringIO
    from Bio import Phylo
    from phyml_ui.tree_viewer import TreeViewerWidget
    widget = TreeViewerWidget()
    qtbot.addWidget(widget)
    tree = Phylo.read(StringIO('(A:1,B:1,(C:1,D:1):2);'), 'newick')
    widget.load_tree_object(tree, 'quartet')
    widget.set_conflicts([dict(A='A',B='B',C='C',D='D',sCF=10.,sDF1=80.,sDF2=10.)])
    from matplotlib.colors import to_hex
    for layout in ('rect','slanted','circle'):
        widget.set_layout(layout)
        assert '#d44840' in {to_hex(c) for col in widget.ax.collections for c in col.get_colors()}
    widget.outgroup = 'C'
    widget._rerender()
    assert '#d44840' in {to_hex(c) for col in widget.ax.collections for c in col.get_colors()}
    widget.signal_toggle.setChecked(False)
    assert '#d44840' not in {to_hex(c) for col in widget.ax.collections for c in col.get_colors()}
    widget.load_tree_object(tree, 'new')
    assert not widget.conflicts


def test_spr_settings_and_preset_round_trip(window):
    from phyml_core import presets
    window.engine_setting = 'phyrust'
    window.update_models()
    controls = dict(model='AUTO-AICc', phyrust_search='SPR', phyrust_starts='3')
    window.params.set_params(controls)
    params = window.get_current_config()
    for key, value in controls.items():
        assert params[key] == value
        assert presets.extract(params)[key] == value
    window.engine_setting = 'iqtree'
    window.update_models()
    assert window.params.pr_box.isHidden()
    assert 'phyrust_search' not in window.params.params()


def test_new_dna_models_round_trip(window):
    window.engine_setting = 'phyrust'
    window.update_models()
    for model in ('F81', 'TN93', 'F81+I+G4', 'TN93+G4'):
        window.params.set_params(dict(model=model))
        assert window.get_current_config()['model'] == model


def test_protein_partitions_roundtrip(window, tmp_path):
    from phyml_core import presets
    window.engine_setting = 'phyrust'
    window.update_models()
    settings = dict(datatype='aa', model='PARTITIONED', phyrust_partitions=str(tmp_path/'proteins.txt'))
    window.params.set_params(settings)
    assert not window.params.pr_row.isHidden()
    config = presets.extract(window.get_current_config())
    assert all(config[k] == v for k,v in settings.items())
    window.params.set_params({'model':'LG'})
    assert window.params.pr_row.isHidden()
    assert 'phyrust_partitions' not in window.params.params()


def test_protein_auto_models(window):
    window.engine_setting = 'phyrust'
    window.update_models()
    for model in ('AUTO-AIC', 'AUTO-AICc', 'AUTO-BIC', 'WAG+F+I+G4'):
        window.params.set_params(dict(datatype='aa', model=model))
        assert window.get_current_config()['model'] == model


def test_guided_protein_search(window):
    window.engine_setting = 'phyrust'
    window.update_models()
    controls = dict(datatype='aa', model='LGWAG+G4', phyrust_search='GUIDED', phyrust_starts='4')
    window.params.set_params(controls)
    params = window.get_current_config()
    assert all(params[k] == v for k, v in controls.items())
    window.params.set_params(dict(model='AUTO-BIC'))
    assert window.params.pr_search.currentData() == 'SPR'


def test_phase2_controls_and_support_roundtrip(window, tmp_path):
    from phyml_core import presets
    window.engine_setting = 'phyrust'
    window.update_models()
    controls = dict(datatype='aa', model='Q.PFAM+R3', support_method='abayes', phyrust_scfl=True)
    window.params.set_params(controls)
    cfg = window.get_current_config()
    assert cfg['model'] == 'Q.PFAM+R3' and cfg['support_method'] == 'abayes' and cfg['phyrust_scfl'] is True
    assert not window.params.le_bootstrap_replicates.isEnabled()
    window.params.set_params(dict(support_method='tbe'))
    assert window.params.le_bootstrap_replicates.isEnabled()
    window.params.set_params(dict(model='PARTITIONED', phyrust_partitions=str(tmp_path/'p.txt'),
                                  phyrust_proportional=True))
    assert not window.params.pr_proportional.isHidden()
    extracted = presets.extract(window.get_current_config())
    assert extracted['phyrust_proportional'] is True and extracted['phyrust_scfl'] is True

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


def test_phase3_models_and_diagnostic_tabs(window):
    from phyml_core.runner import FileResult
    window.engine_setting = 'phyrust'
    window.update_models()
    for datatype, model in (('aa', 'LG+C20+G4'), ('aa', 'Q.PFAM+C10+R3'), ('nt', 'UNREST+G4')):
        window.params.set_params(dict(datatype=datatype, model=model))
        assert window.get_current_config()['model'] == model

    rp = window.result_tabs
    # Initially all optional diagnostic tabs are hidden/absent.
    assert rp.indexOf(rp.composition_tab) < 0
    assert rp.indexOf(rp.tests_tab) < 0
    assert rp.indexOf(rp.roots_tab) < 0

    fake = FileResult(
        file='demo.fa',
        status='ok',
        tree='((a:0.1,b:0.1):0.05,(c:0.2,d:0.2):0.05);',
        stats={
            'model': 'UNREST+G4', 'taxa': '4', 'lnL': '-120.5', 'gamma': '1.2', 'time': '0.1 seconds',
            'rooted': 'true', 'root_edge': '2', 'root_prob': '0.842100', 'composition_failed': '1',
            'signals': [dict(edge=2, length='0.05', sCF=80.0, sDF1=10.0, sDF2=10.0,
                             sCF_L=82.5, sDF1_L=9.0, sDF2_L=8.5,
                             used=1, sampled=1, decisive=10, A='a', B='b', C='c', D='d')],
            'composition': [
                dict(taxon='a', sites=100, chi2=1.2, df=3, p_value=0.75, status='passed'),
                dict(taxon='d', sites=100, chi2=18.4, df=3, p_value=0.0003, status='failed'),
            ],
            'topology_tests': [
                dict(rank=1, lnL=-120.5, deltaL=0.0, p_KH=0.81, p_SH=1.0, c_ELW=0.78),
                dict(rank=2, lnL=-123.1, deltaL=2.6, p_KH=0.19, p_SH=0.22, c_ELW=0.22),
            ],
            'roots': [
                dict(edge=2, lnL=-120.5, deltaL=0.0, root_prob=0.8421, position=0.5,
                     left_taxa='a,b', right_taxa='c,d'),
                dict(edge=0, lnL=-122.2, deltaL=1.7, root_prob=0.1579, position=0.3,
                     left_taxa='a', right_taxa='b,c,d'),
            ],
        },
    )
    rp.show_stats(fake)
    assert rp.indexOf(rp.signal_tab) >= 0
    assert rp.indexOf(rp.composition_tab) >= 0 and rp.composition.rowCount() == 2
    assert rp.indexOf(rp.tests_tab) >= 0 and rp.topology_tests.rowCount() == 2
    assert rp.indexOf(rp.roots_tab) >= 0 and rp.roots.rowCount() == 2
    assert not rp.signals.isColumnHidden(rp.signals.keys.index('sCF_L'))

    # Clearing stats hides all diagnostic tabs cleanly.
    rp.show_stats(None)
    assert rp.indexOf(rp.composition_tab) < 0
    assert rp.indexOf(rp.tests_tab) < 0
    assert rp.indexOf(rp.roots_tab) < 0


def test_auto_full_ui_roundtrip_and_guide_tree_tab_title(window):
    from phyml_core.runner import FileResult
    window.engine_setting = 'phyrust'
    window.update_models()
    for datatype in ('nt', 'aa'):
        for model in ('AUTO-FULL', 'AUTO-FULL-AIC', 'AUTO-FULL-AICc'):
            window.params.set_params(dict(datatype=datatype, model=model))
            assert window.get_current_config()['model'] == model

    rp = window.result_tabs
    fake = FileResult(
        file='primates.fa',
        status='ok',
        tree='(a:0.1,b:0.1,(c:0.2,d:0.2):0.05);',
        stats={
            'model': 'MTREV+R3', 'taxa': '7', 'lnL': '-14561.96', 'time': '1.2 seconds',
            'criterion': 'BIC', 'selection_basis': 'guide-tree',
            'models': [
                dict(model='MTREV+R3', lnL=-14561.96, k=15, AIC=29153.9, BIC=29245.6, dBIC=0.0, wBIC=1.0),
                dict(model='LG+G4', lnL=-15447.16, k=12, AIC=30918.3, BIC=30991.7, dBIC=1746.1, wBIC=0.0),
            ],
        },
    )
    rp.show_stats(fake)
    tab_text = rp.tabText(rp.indexOf(rp.models))
    assert 'PhyRust' in tab_text and 'BIC' in tab_text and 'ModelFinder' in tab_text
    assert rp.models.rowCount() == 2


def test_diagnostics_linked_to_tree_viewer(window):
    from io import StringIO
    from Bio import Phylo
    from phyml_core.runner import FileResult

    tv = window.tree_view
    tree = Phylo.read(StringIO('((A:0.1,B:0.1):0.05,(C:0.2,D:0.2):0.05);'), 'newick')
    tv.load_tree_object(tree, 'diag_test')

    # 1. sCF vs sCF_L metric switch updates conflict overlay colors.
    rows = [dict(edge=2, length='0.05', sCF=75.0, sDF1=15.0, sDF2=10.0,
                 sCF_L=30.0, sDF1_L=55.0, sDF2_L=15.0,
                 used=1, sampled=1, decisive=10, A='A', B='B', C='C', D='D')]
    tv.set_conflicts(rows)
    assert not tv.signal_metric_combo.isHidden()
    assert not tv.conflicts  # sCF=75% -> no conflict under parsimony sCF
    tv.signal_metric_combo.setCurrentIndex(1)  # switch to sCF_L (30% vs 55% -> red conflict!)
    assert len(tv.conflicts) == 1 and '#d44840' in tv.conflicts.values()

    # 2. Composition test highlights failed taxa in bold red.
    tv.set_composition([
        dict(taxon='A', sites=100, chi2=1.0, df=3, p_value=0.80, status='passed'),
        dict(taxon='D', sites=100, chi2=19.2, df=3, p_value=0.0002, status='failed'),
    ])
    assert tv.biased_taxa == {'D'}
    assert not tv.comp_toggle.isHidden()

    # 3. Clicking a candidate root edge in ML Rooting tab reroots the tree viewer.
    fake = FileResult(
        file='demo.fa', status='ok', tree='',
        stats={'roots': [
            dict(edge=0, lnL=-120.5, deltaL=0.0, root_prob=0.81, position=0.4,
                 left_taxa='A', right_taxa='B,C,D'),
        ]},
    )
    window.result_tabs.show_stats(fake)
    window.result_tabs._emit_root_selected(0, 0)
    assert tv._root_clade_targets == ('A',)
    assert '0.810' in tv._root_note


def test_alignment_dialog_trimming_controls(window, tmp_path, qtbot):
    from phyml_ui.alignment_view import AlignmentDialog

    fa = tmp_path / 'align.fa'
    fa.write_text('>a\nAA-T\n>b\nAA-T\n>c\nCC-G\n>d\nCC-G\n', encoding='utf-8')
    dlg = AlignmentDialog(str(fa), 'nt', window)
    qtbot.addWidget(dlg)
    assert dlg.trim_save_btn.isEnabled()
    assert '3/4' in dlg.trim_summary_label.text()
    dlg.trim_preview.setChecked(True)
    assert dlg.grid.keep_mask == [True, True, False, True]
    dlg.trim_mode.setCurrentIndex(1)  # smart-gap
    assert dlg.trim_gap.isEnabled()
    assert dlg.grid.keep_mask == [True, True, False, True]
    dlg.trim_mode.setCurrentIndex(2)  # strict
    assert not dlg.trim_gap.isEnabled()
    assert dlg.grid.keep_mask == [True, True, False, True]


def test_partition_merge_and_gcf_gui_controls(window, tmp_path):
    from phyml_core.engines import ENGINES
    from phyml_core.runner import FileResult

    window.params.set_engine(ENGINES['phyrust'])
    window.params.set_params(dict(
        datatype='nt', model='PARTITIONED', phyrust_merge=True, phyrust_gcf=True,
    ))
    assert not window.params.pr_merge.isHidden()
    assert not window.params.pr_gcf.isHidden()
    p = window.params.params()
    assert p['phyrust_merge'] is True
    assert p['phyrust_gcf'] is True

    # TreeViewer switches sCF <-> sCF_L <-> gCF cleanly and ResultsPanel reveals gCF columns.
    nwk = tmp_path / 'gcf.nwk'
    nwk.write_text('((A:0.1,B:0.1):0.2,(C:0.1,D:0.1):0.2);\n', encoding='utf-8')
    tv = window.tree_view
    tv.load_tree(str(nwk))
    row = dict(
        edge=1, length=0.2, sCF=75.0, sDF1=15.0, sDF2=10.0,
        sCF_L=68.0, sDF1_L=20.0, sDF2_L=12.0,
        gCF=25.0, gDF1=55.0, gDF2=20.0, gDFP=0.0, gN=4,
        used=10, sampled=10, decisive=10, A='A', B='B', C='C', D='D',
    )
    tv.set_conflicts([row])
    assert not tv.signal_metric_combo.isHidden()
    assert tv.signal_metric_combo.count() == 3
    gcf_idx = tv.signal_metric_combo.findData('gcf')
    assert gcf_idx >= 0
    tv.signal_metric_combo.setCurrentIndex(gcf_idx)
    assert '#d44840' in tv.conflicts.values()

    fake = FileResult(
        file='demo.fa', status='ok', tree=str(nwk),
        stats={'signals': [row], 'pmsf': 'true', 'merged_partitions': '2', 'gcf_loci': '4'},
    )
    window.result_tabs.show_stats(fake)
    sig = window.result_tabs.signals
    assert not sig.isColumnHidden(sig.keys.index('gCF'))
    assert not sig.isColumnHidden(sig.keys.index('gN'))


def test_partition_dialog_presets_and_validation(window, qtbot):
    from phyml_ui.partition_dialog import (
        PartitionDialog, expand_ranges, format_partition_rows,
        parse_partition_text, validate_partition_rows,
    )

    assert expand_ranges('1-9\\3') == [1, 4, 7]
    dlg = PartitionDialog('', 'nt', 90, window)
    qtbot.addWidget(dlg)
    dlg._preset_codons3()
    rows = dlg.rows()
    assert len(rows) == 3
    assert rows[0][1:] == ('codon1', '1-90\\3')
    assert rows[2][1:] == ('codon3', '3-90\\3')
    ok, msg = validate_partition_rows(rows, 90)
    assert ok and '90 sites' in msg
    assert dlg.btn_save.isEnabled()

    # Round-trip text serialization and overlap rejection.
    text = format_partition_rows(rows)
    assert parse_partition_text(text) == rows
    ok_bad, err = validate_partition_rows([('JC69', 'a', '1-10'), ('JC69', 'b', '5-15')], 20)
    assert not ok_bad and 'overlaps' in err

    # Verify ASR checkbox and p_AU column in Topology tests tab.
    from phyml_core.engines import ENGINES
    from phyml_core.runner import FileResult
    window.params.set_engine(ENGINES['phyrust'])
    window.params.set_params(dict(datatype='nt', model='GTR+G4', phyrust_asr=True))
    assert window.params.params()['phyrust_asr'] is True
    fake = FileResult(
        file='demo.fa', status='ok', tree='',
        stats={
            'asr_nodes': '3',
            'topology_tests': [dict(rank=1, lnL=-100.0, deltaL=0.0, p_KH=0.9, p_SH=0.95, p_AU=0.97, c_ELW=0.92)],
        },
    )
    window.result_tabs.show_stats(fake)
    assert 'p_AU' in window.result_tabs.topology_tests.keys
    assert window.result_tabs.topology_tests.rowCount() == 1


def test_ufboot_and_fo_models_in_gui(window):
    from phyml_core.engines import ENGINES
    from phyml_core.runner import FileResult
    window.params.set_engine(ENGINES['phyrust'])
    window.params.set_params(dict(datatype='nt', model='GTR+FO+G4', support_method='ufb',
                                  bootstrap_replicates='1000'))
    cfg = window.params.params()
    assert cfg['model'] == 'GTR+FO+G4'
    assert cfg['support_method'] == 'ufb'
    assert window.params.le_bootstrap_replicates.isEnabled()

    window.params.set_params(dict(datatype='aa', model='LG+FO+G4', support_method='ufb'))
    assert window.params.params()['model'] == 'LG+FO+G4'

    fake = FileResult(
        file='demo.fa', status='ok', tree='',
        stats={'ufboot_trees': '240', 'ufboot_corr': '0.9992',
               'evaluated_tree': 'true', 'tested_trees': '4'},
    )
    window.result_tabs.show_stats(fake)
    vals = [window.result_tabs.stats_table.item(i, 1).text()
            for i in range(window.result_tabs.stats_table.rowCount())]
    assert '240' in vals and '0.9992' in vals and '4' in vals

    # Dual SH-aLRT+UFBoot, seed, custom matrix, fixed tree, and test trees in ParamsPanel.
    window.params.set_params(dict(
        datatype='nt', model='TIM2+I+R3', support_method='sh-alrt+ufb',
        bootstrap_replicates='1000', phyrust_seed='42',
        phyrust_tree='/tmp/user.nwk', phyrust_evaluate=True,
        phyrust_test_trees='/tmp/cands.nwk',
    ))
    cfg2 = window.params.params()
    assert cfg2['model'] == 'TIM2+I+R3' and cfg2['support_method'] == 'sh-alrt+ufb'
    assert cfg2['phyrust_seed'] == '42' and cfg2['phyrust_evaluate'] is True
    assert window.params.le_bootstrap_replicates.isEnabled()
    window.params.set_params(dict(datatype='aa', model='CUSTOM+G4', phyrust_matrix='/tmp/q.dat'))
    assert not window.params.pr_matrix_row.isHidden()
    assert window.params.params()['phyrust_matrix'] == '/tmp/q.dat'

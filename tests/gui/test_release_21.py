from io import StringIO
from pathlib import Path

import pytest
from Bio import Phylo
from openpyxl import load_workbook
from PySide6.QtWidgets import QCheckBox, QDialog, QFileDialog, QMessageBox

from phyml_core import alignment, report
from phyml_core.runner import FileResult, RunResult
from phyml_ui.tree_viewer import consensus_tree, rf_distance, support_value, tree_splits


def tree(text):
    return Phylo.read(StringIO(text), 'newick')


def test_polytomy_and_taxon_validation():
    resolved = tree('((A,B),C,D);')
    assert rf_distance(resolved, tree('(A,B,C,D);')) == (1, 1)
    for text in ['(A,B,C,E);', '(A,B,C,D,D);']:
        with pytest.raises(ValueError):
            rf_distance(resolved, tree(text))


def test_consensus_counts_names_independently_of_order():
    a, b = tree('((A,B),C,D);'), tree('((C,D),B,A);')
    c = tree('((B,C),A,D);')
    assert tree_splits(consensus_tree([a,b,c], 50)) == tree_splits(a)
    assert not tree_splits(consensus_tree([a,b,c], 100))
    assert not tree_splits(consensus_tree([a,c], 50))


def test_support_units():
    branch = tree('((A,B)0.95,C,D);').root.clades[0]
    assert support_value(branch, 'fraction') == 95
    assert support_value(branch, 'percent') == .95
    dual = tree('((A,B)80/98,C,D);').root.clades[0]
    assert support_value(dual, 'sh') == 80
    assert support_value(dual, 'percent') == 98


def test_reopen_and_restore_normalized_run(window, tmp_path):
    window.engine_setting = 'iqtree'
    window.update_models()
    window.params.set_params(dict(support_method='both', bootstrap_replicates='50'))
    window._run_config = window.get_current_config()
    window._run_inputs = [str(tmp_path / 'x.fa')]
    window._run_out_dir = str(tmp_path)
    record = FileResult(window._run_inputs[0], 'ok', stats={'model':'JC','AIC':'21',
                        'models':[{'model':'JC','AIC':'21'}]})
    window.pipeline_finished(RunResult([record], False))
    assert window._history_records[0]['params']['bootstrap_replicates'] == '1000'
    window.nav.history_list.setCurrentRow(0)
    window._restore_run()
    assert window.params.le_bootstrap_replicates.text() == '1000'
    window._open_history_entry(0)
    assert window.result_tabs.models.rowCount() == 1
    assert window.result_tabs.comparison.rowCount() == 1
    window.result_tabs.begin_run(['x'])
    assert window.result_tabs.stats_table.rowCount() == window.result_tabs.models.rowCount() == 0
    book = load_workbook(tmp_path / report.XLSX_NAME)
    assert book['History'].max_row == book['ModelFinder'].max_row == 2
    assert book['Statistics']['F2'].value == 21
    first = (tmp_path / report.CSV_NAME).read_bytes()
    repeat = report.write_summary([], str(tmp_path))
    assert Path(repeat[0]).parent != tmp_path
    assert (tmp_path / report.CSV_NAME).read_bytes() == first


def test_alignment_preview(tmp_path):
    path = tmp_path / 'x.fa'
    path.write_text('>A:B\nAAA\n>A.B\nACA\n')
    assert 'A?A' in alignment.preview(path)
    assert alignment.summarize(path, check_ids=True)['warning']


def test_viewer_export_compare_and_clear(window, tmp_path, monkeypatch):
    viewer = window.tree_view
    a, b = tmp_path / 'a.nwk', tmp_path / 'b.nwk'
    a.write_text('((A:1,B:1)92:1,C:1,D:1);')
    b.write_text('((A:1,C:1)88:1,B:1,D:1);')
    viewer.load_tree(str(a))
    viewer.outgroup_combo.setCurrentIndex(1)
    dest = tmp_path / 'out.nwk'
    monkeypatch.setattr(QFileDialog, 'getSaveFileName', lambda *args: (str(dest), 'Newick (*.nwk)'))
    monkeypatch.setattr(QMessageBox, 'warning', lambda *args: pytest.fail(str(args)))
    viewer._export()
    saved = Phylo.read(dest, 'newick')
    assert len(saved.root.clades) == 2
    assert tree_splits(saved) == tree_splits(viewer.tree)
    paths = iter([str(a),str(b)])
    monkeypatch.setattr(QFileDialog, 'getOpenFileName', lambda *args: (next(paths), ''))
    def check(dialog):
        dialog.findChild(QCheckBox).setChecked(True)
    monkeypatch.setattr(QDialog, 'exec', check)
    viewer._compare()
    viewer.clear_tree()
    assert viewer.tree is None


def test_update_check_is_opt_in(window, monkeypatch):
    from phyml_ui import main_window
    from PySide6.QtCore import QObject, Signal

    class Reply(QObject):
        finished = Signal()

        def readAll(self):
            return b'{"tag_name":"v2.2.0"}'

    reply = Reply()

    class Network:
        def __init__(self, parent):
            pass

        def get(self, request):
            assert request.url().host() == 'api.github.com'
            return reply

    assert not window.check_updates and not hasattr(window, 'network')
    monkeypatch.setattr(main_window, 'QNetworkAccessManager', Network)
    window._check_release()
    reply.finished.emit()
    assert 'v2.2.0' in window.status.currentMessage()

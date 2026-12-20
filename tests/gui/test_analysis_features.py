import hashlib
import json
import os

import pytest
from matplotlib.figure import Figure
from openpyxl import load_workbook
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QFileDialog

from phyml_core import report
from phyml_core.engines.iqtree import parse_iqtree_stats
from phyml_core.history import new_record
from phyml_core.runner import FileResult
from phyml_ui.alignment_view import AlignmentDialog, PROTEIN
from phyml_ui.studies import Studies
from phyml_ui.tree_viewer import synchronize_axes
from phyml_ui.updates import package, store_verified


def test_history_projects(window, monkeypatch, tmp_path):
    for name in ['a', 'b']:
        window.history_store.append(new_record(inputs=[name], engine='phyml', params={},
                                                files=[], duration_s=1))
    window._refresh_history()
    dialog = Studies(window)
    dialog.table.selectRow(0)
    dialog.name.setText('Rodents')
    dialog.note.setPlainText('cytb')
    dialog.save_run()
    dialog.project.setCurrentIndex(dialog.project.findData('Rodents'))
    assert dialog.table.isRowHidden(1) and not dialog.table.isRowHidden(0)
    dialog.search.setText('other')
    assert dialog.table.isRowHidden(0)
    dialog.search.setText('cytb')
    dialog.table.selectRow(0)
    out = tmp_path / 'export.json'
    monkeypatch.setattr(QFileDialog, 'getSaveFileName', lambda *args: (str(out), ''))
    dialog.export_runs()
    records = json.loads(out.read_text(encoding='utf8'))
    assert len(records) == 1 and records[0]['notes'] == 'cytb'


def test_colored_alignment(window, tmp_path):
    path = tmp_path / 'a.fa'
    path.write_text('>x\nATT\n>y\nACT\n')
    grid = AlignmentDialog(path, 'aa', window).grid
    assert grid.colors is PROTEIN and grid.rowCount() == 3
    assert grid.data(grid.index(2, 1), Qt.DisplayRole) == '?'
    assert grid.data(grid.index(0, 0), Qt.BackgroundRole).name() == PROTEIN['A']


def test_shared_axes_fraction():
    fig = Figure()
    a, b = fig.subplots(1, 2)
    a.set_xlim(0, 5)
    b.set_xlim(-2, 8)
    synchronize_axes([a,b])
    a.set_xlim(1, 3)
    assert b.get_xlim() == (0, 4)
    b.set_ylim(.25, .75)
    assert a.get_ylim() == (.25, .75)


def test_update_verification(tmp_path):
    data = b'package'
    digest = hashlib.sha256(data).hexdigest()
    filename = 'phymlGUI-2.4.0-' + ('windows-x64.zip' if os.name == 'nt' else 'x86_64.AppImage')
    url = 'https://github.com/adrobi/phymlGUI/releases/download/v2.4.0/' + filename
    payload = dict(tag_name='v2.4.0', assets=[dict(browser_download_url=url, digest='sha256:' + digest)])
    assert package(payload) == (filename, url, digest)
    payload['assets'][0]['browser_download_url'] += '.other'
    assert package(payload) is None
    with pytest.raises(ValueError):
        store_verified(tmp_path, filename, b'broken', digest)
    assert not (tmp_path / filename).exists()
    assert store_verified(tmp_path, filename, data, digest).read_bytes() == data
    with pytest.raises(FileExistsError):
        store_verified(tmp_path, filename, data, digest)


def test_scores_and_chart(tmp_path):
    path = tmp_path / 'model.iqtree'
    path.write_text('JC -22 60 + 0.25 61 + 0.4 65 + 0.60\nGTR -18 58 + 0.75 60 + 0.6 66 + 0.40\n')
    stats = parse_iqtree_stats(path)
    a,b = stats['models']
    assert a['dAIC'] == 2 and a['dBIC'] == 0 and b['dAICc'] == 0 and b['wBIC'] == '0.40'
    files = [FileResult('a.fa', 'ok', stats=stats)]
    _, out = report.write_summary(report.summary_rows(files), tmp_path, files=files)
    book = load_workbook(out)
    assert len(book['Charts']._charts) == 1
    assert book['ModelFinder']['E2'].value == 0
    assert len(book['ModelFinder'].conditional_formatting) == 3


def test_raxml_options(window):
    window.engine_setting = 'raxml'
    window.update_models()
    params = dict(raxml_start='rand', raxml_count='7', raxml_search='classic',
                  raxml_seed='17', raxml_metric='tbe', support_method='bootstrap')
    window.params.set_params(params)
    config = window.get_current_config()
    assert all(config[k] == v for k,v in params.items())
    cmd = window.engines['raxml'].command('r','x.phy',config)
    assert 'rand{7}' in cmd and '17' in cmd and 'tbe' in cmd

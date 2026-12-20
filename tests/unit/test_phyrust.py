import subprocess
from pathlib import Path

import pytest
from Bio import Phylo

from phyml_core.engines import ENGINES
from phyml_core.paths import AppPaths

ROOT = Path(__file__).resolve().parents[2]


def test_phyrust_contract(tmp_path):
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    params = dict(datatype='nt', model='K80', support_method='bootstrap',
                  bootstrap_replicates='4', mpi_np='2', phyrust_path=__file__)
    assert not engine.validate(params, paths)
    for invalid in [dict(datatype='aa'), dict(model='GTR+G'), dict(mpi_np='0'),
                    dict(support_method='both'), dict(bootstrap_replicates='0')]:
        assert engine.validate(dict(params, **invalid), paths)
    assert not engine.normalize(dict(params, use_mpi=True))[0]['use_mpi']


@pytest.mark.parametrize('model', ['JC69', 'K80', 'HKY85', 'GTR', 'F81', 'TN93', 'HKY85+I+G4'])
def test_phyrust_execution(tmp_path, model):
    engine = ENGINES['phyrust']
    exe = engine.executable({}, AppPaths(str(ROOT), str(tmp_path)))
    if not exe:
        pytest.skip('build PhyRust into bin/ first')
    source = tmp_path / 'test.phy'
    source.write_text('4 12\nA ACGTACGTAC\nB ACGTACGTAC\nC TGAATCGTAC\nD TGAATCGTAC\n\nGT\nGA\nGT\nGC\n')
    outputs = engine.outputs(str(source))
    results = []
    for threads in ('1', '2'):
        params = dict(model=model, support_method='bootstrap', bootstrap_replicates='4', mpi_np=threads)
        subprocess.run(engine.command(exe, str(source), params), check=True)
        assert len(list(Phylo.parse(outputs.boot_trees, 'newick'))) == 4
        tree = Phylo.read(outputs.tree, 'newick')
        assert any({t.name for t in n.get_terminals()} in ({'A','B'}, {'C','D'})
                   and n.confidence is not None for n in tree.get_nonterminals())
        stats = engine.parse_stats(outputs)
        assert stats['model'] == model and float(stats['lnL']) < 0
        results.append((Path(outputs.tree).read_text(), Path(outputs.boot_trees).read_text()))
    assert results[0] == results[1]


def test_jc69_likelihood_from_exported_tree(tmp_path):
    """Enumerate all 16 internal state pairs independently of Rust pruning."""
    import math
    engine = ENGINES['phyrust']
    exe = engine.executable({}, AppPaths(str(ROOT), str(tmp_path)))
    if not exe:
        pytest.skip('build PhyRust into bin/ first')
    seqs = dict(A='AACCGGTTACGTATCATGTAAAAT', B='AACCGGTGACGTATCATGTCAAAT',
                C='AACCGGTTACGTATCATGGATAAT', D='ACTCGGTTACGTATCATGTAAACT')
    source = tmp_path / 'quartet.fa'
    source.write_text(''.join(f'>{k}\n{v}\n' for k, v in seqs.items()))
    subprocess.run([exe, str(source)], check=True)
    files = engine.outputs(str(source))
    tree = Phylo.read(files.tree, 'newick')
    inner, = [c for c in tree.root.clades if not c.is_terminal()]
    tips = [c for c in tree.root.clades if c.is_terminal()]

    def p(i, j, length):
        return .25 + ((i == j) - .25) * math.exp(-4 * length / 3)

    def pair(state, children, site):
        return math.prod(p(state, seqs[c.name][site], c.branch_length) for c in children)

    expected = sum(math.log(sum(
        .25 * pair(i, tips, k) * p(i, j, inner.branch_length) * pair(j, inner.clades, k)
        for i in 'ACGT' for j in 'ACGT')) for k in range(24))
    assert float(engine.parse_stats(files)['lnL']) == pytest.approx(expected, abs=1e-7)


def test_rate_models_and_quartet_signal(tmp_path):
    engine = ENGINES['phyrust']
    for base in ('JC69', 'K80', 'HKY85', 'GTR', 'F81', 'TN93'):
        for suffix in ('+G4', '+I', '+I+G4'):
            assert base + suffix in engine.models('nt')
    exe = engine.executable({}, AppPaths(str(ROOT), str(tmp_path)))
    if not exe:
        pytest.skip('build PhyRust into bin/ first')
    source = tmp_path / 'signal.fa'
    source.write_text('>A\nAAAAAAAAN\n>B\nAAAAAACCA\n>C\nCCCCCCACA\n>D\nCCCCCCCAA\n')
    subprocess.run([exe, str(source), '--model', 'JC69+I+G4'], check=True)
    stats = engine.parse_stats(engine.outputs(str(source)))
    assert float(stats['gamma']) > 0 and 0 <= float(stats['pinv']) < 1
    row, = stats['signals']
    assert float(row['sCF']) == 75
    assert float(row['sDF1']) == float(row['sDF2']) == 12.5
    assert int(row['decisive']) == 8


def test_uninformative_quartets_and_safe_pipeline_rerun(tmp_path):
    from phyml_core.runner import PipelineRunner
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    if not engine.executable({}, paths):
        pytest.skip('build PhyRust into bin/ first')
    source = tmp_path / 'weak.fa'
    source.write_text('>A\nACGT\n>B\nACGT\n>C\nACGT\n>D\nACGA\n')
    sentinel = tmp_path / 'weak.phy.phyrust.signals.tsv'
    sentinel.write_text('keep')
    params = dict(engine='phyrust', model='HKY85+I', support_method='0', mpi_np='1')
    result = PipelineRunner(params, str(source), paths).run()
    assert result.success, result.files
    stats = result.files[0].stats
    assert 0 <= float(stats['pinv']) < 1
    row, = stats['signals']
    assert row['used'] == row['decisive'] == 0
    assert row['sCF'] == row['sDF1'] == row['sDF2'] == '—'
    assert sentinel.read_text() == 'keep'


def test_auto_selection_and_spr(tmp_path):
    import math
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')
    source = tmp_path / 'select.fa'
    source.write_text('>A\nACGTACGTACGTACGT\n>B\nACGTACGAACGTACGT\n>C\nTCGAGCTAAGGTACGT\n>D\nTCGAGCTAAGGAACGT\n')
    for criterion in ['BIC', 'AIC', 'AICc']:
        params = dict(model='AUTO-'+criterion, phyrust_search='SPR', phyrust_starts='2')
        assert not engine.validate(params, paths)
        subprocess.run(engine.command(exe, str(source), params), check=True)
        stats = engine.parse_stats(engine.outputs(str(source)))
        rows = stats['models']
        assert len(rows) == 24
        assert stats['model'] == min((r for r in rows if criterion in r), key=lambda r:r[criterion])['model']
        assert sum(r.get('w'+criterion,0) for r in rows) == pytest.approx(1)
        assert math.isclose(float(stats['lnL']), next(r['lnL'] for r in rows if r['model']==stats['model']))
        assert int(stats['starts']) == 2 and stats['search'] == 'SPR'
        assert 'AICc' not in next(r for r in rows if r['model']=='GTR+I+G4')


@pytest.mark.parametrize('datatype,model', [('aa','LG'), ('aa','PARTITIONED'), ('nt','PARTITIONED')])
def test_partition_pipeline(tmp_path, datatype, model):
    from phyml_core.runner import PipelineRunner
    paths = AppPaths(str(ROOT), str(tmp_path))
    if not ENGINES['phyrust'].executable({},paths):
        pytest.skip('build PhyRust first')
    source = tmp_path/'sample.fa'
    seq = 'ARNDCQEGHILK' if datatype == 'aa' else 'ACGTACGTACGT'
    source.write_text(''.join(f'>{label}\n{seq[i:]+seq[:i]}\n' for i,label in enumerate('abcd')))
    spec = tmp_path/'test partitions.txt'
    spec.write_text('LG, one = 1-6\nWAG, two = 7-12' if datatype == 'aa' else
                    'HKY85, one = 1-6\nTN93, two = 7-12')
    params = dict(engine='phyrust', datatype=datatype, model=model, phyrust_partitions=str(spec),
                  support_method='bootstrap', bootstrap_replicates='2', mpi_np='2')
    result = PipelineRunner(params, str(source), paths).run()
    assert result.success, result.files
    stats = result.files[0].stats
    assert stats['model'] == model
    if model == 'PARTITIONED':
        scores = [float(stats['partition.'+k].split('\t')[2]) for k in ('one','two')]
        assert sum(scores) == pytest.approx(float(stats['lnL']),abs=1e-7)
        spec.write_text('LG, one = 1-8\nWAG, two = 7-12')
        assert not PipelineRunner(params,str(source),paths).run().success


def test_protein_auto_and_stratified_selection(tmp_path):
    import math
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust first')
    source = tmp_path / 'proteins.fa'
    aa = 'ARNDCQEGHILKMFPSTWYV'
    source.write_text(''.join(f'>{label}\n{aa}{aa[:17]}{c*3}\n' for label,c in zip('abcd','ARNV')))
    parts = tmp_path/'parts.txt'
    parts.write_text('AUTO-AICc, left = 1-20\nAUTO-BIC, right = 21-40')
    for model in ('AUTO-AIC','PARTITIONED','LG+F+I+G4'):
        params = dict(model=model, datatype='aa', mpi_np='2', phyrust_partitions=str(parts),
                      support_method='bootstrap', bootstrap_replicates='2')
        assert not engine.validate(params, paths)
        subprocess.run(engine.command(exe,str(source),params),check=True)
        outputs = engine.outputs(str(source))
        stats = engine.parse_stats(outputs)
        assert len(list(Phylo.parse(outputs.boot_trees, 'newick'))) == 2
        if model == 'LG+F+I+G4':
            assert int(stats['k']) == 26 and float(stats['gamma']) > 0
            assert 0 <= float(stats['pinv']) < 1
            continue
        assert stats['selection_basis'] == 'full-search'
        for part,key in ([('left','AICc'),('right','BIC')] if model=='PARTITIONED' else [('', 'AIC')]):
            rows = [r for r in stats['models'] if r['model'].rpartition(':')[0] == part]
            assert len(rows)==24
            assert int(stats['selection_fits']) >= 24
            for row in rows:
                assert row['BIC'] == pytest.approx(math.log(40)*row['k']-2*row['lnL'])
            assert next(r['k'] for r in rows if r['model'].endswith('LG+F+I+G4')) == min(r['k'] for r in rows)+21
            assert min(r['k'] for r in rows) >= 5
            best = min((r for r in rows if key in r), key=lambda r:r[key])
            assert best['lnL'] == pytest.approx(float(stats['lnL']),abs=1e-8)
            assert best['k'] == int(stats['k'])
            valid = [r for r in rows if key in r]
            winner = min(valid,key=lambda r:r[key])['model'].split(':')[-1]
            assert winner == (stats['partition.'+part].split('\t')[0] if part else stats['model'])
            assert math.isclose(sum(r['w'+key] for r in valid),1)
        if model == 'PARTITIONED':
            assert sum(float(stats['partition.'+p].split('\t')[2]) for p in ['left','right']) == pytest.approx(float(stats['lnL']),abs=1e-7)


def test_guided_mixture_and_ensemble(tmp_path):
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')
    params = dict(datatype='aa', model='LGWAG+G4', phyrust_search='GUIDED', phyrust_starts='4')
    assert not engine.validate(params, paths)
    for model in ('PARTITIONED', 'AUTO-BIC'):
        issues = engine.validate(dict(params, model=model), paths)
        assert any('phyrust_search' in str(issue) for issue in issues)
    src = tmp_path / 'aa.fa'
    src.write_text('>a\nARNDTW\n>b\nVRNDCW\n>c\nGYNDGA\n>d\nYYNDCQ\n>e\nCYNDGE\n>f\nARNDFL\n')
    subprocess.run(engine.command(exe, str(src), params), check=True)
    stats = engine.parse_stats(engine.outputs(str(src)))
    assert stats['guided'] == 'true' and stats['mixture'] == 'LG:0.5,WAG:0.5'
    prefix = str(src)+'.phyrust.'
    trees = list(Phylo.parse(prefix+'ensemble.nwk', 'newick'))
    assert len(trees) == int(stats['unique_topologies'])
    assert 1 <= int(stats['medoid_rank']) <= len(trees) <= int(stats['starts']) <= 4
    assert len(Phylo.read(prefix+'medoid.nwk', 'newick').get_terminals()) == 6
    assert Path(prefix+'ensemble.nwk').read_text().splitlines()[0] == Path(prefix+'treefile').read_text().strip()


def test_no_signals_flag_skips_concordance_report(tmp_path):
    engine = ENGINES['phyrust']
    exe = engine.executable({}, AppPaths(str(ROOT), str(tmp_path)))
    if not exe:
        pytest.skip('build PhyRust into bin/ first')
    for name, seqs, extra in [
        ('dna.fa', '>A\nACGTACGT\n>B\nACGTACGT\n>C\nTGCATGCA\n>D\nTGCATGCA\n', ['--model', 'JC69']),
        ('aa.fa', '>A\nARNDCQEG\n>B\nARNDCQEG\n>C\nHILKMFPS\n>D\nHILKMFPS\n', ['--datatype', 'aa', '--model', 'LG']),
    ]:
        src = tmp_path / name
        src.write_text(seqs)
        subprocess.run([exe, str(src), *extra, '--no-signals'], check=True)
        outputs = engine.outputs(str(src))
        assert Path(outputs.tree).is_file()
        assert not Path(outputs.log).exists()
        stats = engine.parse_stats(outputs)
        assert 'signals' not in stats and float(stats['lnL']) < 0


def test_phyrust_pipeline_writes_utf8_phylip_under_non_utf8_locale(tmp_path, monkeypatch):
    import locale
    from phyml_core.runner import PipelineRunner
    paths = AppPaths(str(ROOT), str(tmp_path))
    if not ENGINES['phyrust'].executable({}, paths):
        pytest.skip('build PhyRust into bin/ first')
    monkeypatch.setattr(locale, 'getpreferredencoding', lambda *a, **kw: 'cp1251')
    source = tmp_path / 'cyrillic.fa'
    source.write_text('>Волк\nACGTACGT\n>Лиса\nACGTACGA\n>Кот\nTGCATGCA\n>Пёс\nTGCATGCG\n', encoding='utf-8')
    params = dict(engine='phyrust', model='JC69', support_method='0', mpi_np='1')
    result = PipelineRunner(params, str(source), paths).run()
    assert result.success, result.files
    assert Path(result.files[0].tree).read_text(encoding='utf-8').count('Волк') == 1


def test_phase2_matrices_freerate_support_and_diagnostics(tmp_path):
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    aa_src = tmp_path / 'prot.fa'
    aa_src.write_text(
        '>t1\nARNDCQEGHILKMFPSTWYVARNDCQEGHILK\n'
        '>t2\nARNDCQEGHILKMFPSTWYVARNDCQEGHILR\n'
        '>t3\nMFPSTWYVARNDCQEGHILKARNDCQEGHILK\n'
        '>t4\nMFPSTWYVARNDCQEGHILKARNDCQEGHILE\n'
        '>t5\nQEGHILKMFPSTWYVARNDCARNDCQEGHILK\n'
    )
    # 1. New empirical matrices + FreeRate + aBayes + sCF_L + composition test
    for model, support in [('Q.PFAM+R3', 'abayes'), ('JTT+G4', 'sh-alrt'), ('VT', 'tbe'), ('MTREV', '0'), ('CPREV', '0')]:
        params = dict(datatype='aa', model=model, support_method=support,
                      bootstrap_replicates='2', phyrust_scfl=(support == 'abayes'))
        assert not engine.validate(params, paths)
        subprocess.run(engine.command(exe, str(aa_src), params), check=True)
        outputs = engine.outputs(str(aa_src))
        stats = engine.parse_stats(outputs)
        assert float(stats['lnL']) < 0
        assert 'composition' in stats and len(stats['composition']) == 5
        if model == 'Q.PFAM+R3':
            assert 'freerate' in stats and len(stats['freerate'].split(',')) == 3
            assert all('sCF_L' in r for r in stats['signals'])
            tree = Phylo.read(outputs.tree, 'newick')
            confs = [c.confidence for c in tree.get_nonterminals() if c.confidence is not None]
            assert confs and all(0.0 <= v <= 1.0 for v in confs)
        elif support == 'sh-alrt':
            tree = Phylo.read(outputs.tree, 'newick')
            confs = [c.confidence for c in tree.get_nonterminals() if c.confidence is not None]
            assert confs and all(0.0 <= v <= 100.0 for v in confs)
        elif support == 'tbe':
            tree = Phylo.read(outputs.tree, 'newick')
            confs = [c.confidence for c in tree.get_nonterminals() if c.confidence is not None]
            assert confs and all(0.0 <= v <= 100.0 for v in confs)

    # 2. DNA FreeRate + proportional partitions (conserved mixed-base block vs divergent block)
    dna_src = tmp_path / 'dna_parts.fa'
    dna_src.write_text(
        '>a\nACGTACGTACACGTACGTAC\n>b\nACGTACGTACACGTACGTAT\n'
        '>c\nACGTACGTACTGCATGCATG\n>d\nACGTACGTGGTGCATGCATC\n'
    )
    part_file = tmp_path / 'parts.txt'
    part_file.write_text('HKY85, slow = 1-10\nGTR+R2, fast = 11-20\n')
    params = dict(datatype='nt', model='PARTITIONED', phyrust_partitions=str(part_file),
                  phyrust_proportional=True, support_method='abayes')
    assert not engine.validate(params, paths)
    subprocess.run(engine.command(exe, str(dna_src), params), check=True)
    stats = engine.parse_stats(engine.outputs(str(dna_src)))
    assert float(stats['partition_rate.fast']) > float(stats['partition_rate.slow'])

    # 3. Independent IQ-TREE 2 cross-check on all 5 new empirical matrices (fixed tree + branch lengths)
    iqtree = ENGINES['iqtree'].executable({}, paths)
    if iqtree:
        for model in ('JTT', 'VT', 'MTREV', 'CPREV', 'Q.PFAM'):
            subprocess.run([exe, str(aa_src), '--datatype', 'aa', '--model', model, '--no-signals'], check=True)
            pr_lnl = float(engine.parse_stats(engine.outputs(str(aa_src)))['lnL'])
            tree_file = engine.outputs(str(aa_src)).tree
            prefix = str(tmp_path / f'iq_{model}')
            iq_model = {'MTREV': 'mtREV', 'CPREV': 'cpREV', 'Q.PFAM': 'Q.pfam'}.get(model, model)
            res = subprocess.run(
                [iqtree, '-s', str(aa_src), '-m', iq_model, '-te', tree_file, '-blfix', '-pre', prefix, '-redo', '-quiet'],
                capture_output=True, text=True, check=True,
            )
            iq_txt = Path(prefix + '.iqtree').read_text(encoding='utf-8')
            iq_lnl = next(float(line.split(':')[1].split()[0]) for line in iq_txt.splitlines()
                          if line.startswith('Log-likelihood of the tree:'))
            assert pr_lnl == pytest.approx(iq_lnl, abs=1e-4), f'{model}: PhyRust={pr_lnl} vs IQ-TREE={iq_lnl}'


def test_phase3_c10_c20_profile_mixtures_and_iqtree_crosscheck(tmp_path):
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    aa_src = tmp_path / 'aa_mix.fa'
    aa_src.write_text(
        '>a\nARNDCQEGHILKMFPSTWYVARNDCQEGHI\n'
        '>b\nVRNDCQEGHILKMFPSTWYVARNDCQEGHI\n'
        '>c\nGYNDCQEGHILKMFPSTWYVLKMFPSTWYV\n'
        '>d\nYYNDCQEGHILKMFPSTWYVLKMFPSTWYV\n'
    )
    # 1. Verify C10, C20, C10+G4, Q.PFAM+C10+R3 end-to-end via engine.command & parse_stats.
    for model, mix_tag in (('LG+C10', 'C10'), ('LG+C20', 'C20'), ('Q.PFAM+C10+R3', 'C10')):
        params = dict(datatype='aa', model=model, support_method='0', mpi_np='2')
        assert not engine.validate(params, paths)
        subprocess.run(engine.command(exe, str(aa_src), params), check=True)
        stats = engine.parse_stats(engine.outputs(str(aa_src)))
        assert stats['model'] == model
        assert stats['mixture'] == mix_tag
        assert float(stats['lnL']) < 0

    # 2. Exact IQ-TREE 2 cross-check on fixed tree for LG+C10 and LG+C20 (uniform fixed weights).
    iqtree = ENGINES['iqtree'].executable({}, paths)
    if iqtree:
        for mix_tag, dat_file in (('C10', ROOT / 'phyrust' / 'matrices' / 'c10.dat'),
                                  ('C20', ROOT / 'phyrust' / 'matrices' / 'c20.dat')):
            model = f'LG+{mix_tag}'
            subprocess.run([exe, str(aa_src), '--datatype', 'aa', '--model', model, '--no-signals'], check=True)
            outputs = engine.outputs(str(aa_src))
            pr_lnl = float(engine.parse_stats(outputs)['lnL'])
            weights = [line.split()[0] for line in dat_file.read_text(encoding='utf-8').splitlines() if line.strip()]
            fmix = ','.join(f'{mix_tag}pi{i+1}:1:{w}' for i, w in enumerate(weights))
            prefix = str(tmp_path / f'iq_{mix_tag}')
            subprocess.run(
                [iqtree, '-s', str(aa_src), '-m', f'LG+FMIX{{{fmix}}}',
                 '-te', outputs.tree, '-blfix', '-pre', prefix, '-redo', '-quiet'],
                capture_output=True, text=True, check=True,
            )
            iq_txt = Path(prefix + '.iqtree').read_text(encoding='utf-8')
            iq_lnl = next(float(line.split(':')[1].split()[0]) for line in iq_txt.splitlines()
                          if line.startswith('Log-likelihood of the tree:'))
            assert pr_lnl == pytest.approx(iq_lnl, abs=1e-3), f'{model}: PhyRust={pr_lnl} vs IQ-TREE={iq_lnl}'


def test_phase3_unrest_ml_rooting_verified_by_scipy(tmp_path):
    import ast
    import numpy as np
    try:
        from scipy.linalg import expm
        from scipy.stats import gamma as scipy_gamma
    except ImportError:
        expm = None
        scipy_gamma = None

    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    dna_src = tmp_path / 'unrest.fa'
    seqs = {
        't1': 'AAAAAAAAAACCCCCCCCCCGGGGGGGGGGTTTTTTTTTTACGTACGT',
        't2': 'AAAAAGGGGGCCCCCTTTTTGGGGGGGGGGTTTTTTTTTTACGTACGA',
        't3': 'GGGGGGGGGGTTTTTTTTTTGGGGGGGGGGTTTTTTTTTTTGCAACGT',
        't4': 'GGGGGGGGGGTTTTTTTTTTAAAAAAAAAACCCCCCCCCCGGCAACGT',
        't5': 'CCCCCCCCCCGGGGGGGGGGAAAAAAAAAATTTTTTTTTTCCGGAATT',
    }
    dna_src.write_text(''.join(f'>{k}\n{v}\n' for k, v in seqs.items()))

    # Validate UNREST rejects unsupported branch support methods.
    bad = engine.validate(dict(datatype='nt', model='UNREST+G4', support_method='abayes'), paths)
    assert any(issue.key == 'invalid_support' for issue in bad)

    pairs = [(0, 1), (0, 2), (0, 3), (1, 0), (1, 2), (1, 3),
             (2, 0), (2, 1), (2, 3), (3, 0), (3, 1), (3, 2)]
    base_idx = {'A': 0, 'C': 1, 'G': 2, 'T': 3}

    for model in ('UNREST', 'UNREST+G4'):
        params = dict(datatype='nt', model=model, support_method='0', mpi_np='2')
        assert not engine.validate(params, paths)
        subprocess.run(engine.command(exe, str(dna_src), params), check=True)
        outputs = engine.outputs(str(dna_src))
        stats = engine.parse_stats(outputs)
        assert stats['model'] == model
        assert stats['rooted'] == 'true'
        assert 'roots' in stats and len(stats['roots']) == 2 * len(seqs) - 3
        prob_sum = sum(r['root_prob'] for r in stats['roots'])
        assert prob_sum == pytest.approx(1.0, abs=1e-4)
        assert stats['roots'][0]['deltaL'] == pytest.approx(0.0, abs=1e-6)
        assert 'composition' in stats and len(stats['composition']) == len(seqs)

        # Independently recompute directed rooted lnL from rooted Newick + unrest_rates via scipy.linalg.expm.
        tree = Phylo.read(outputs.tree, 'newick')
        assert len(tree.root.clades) == 2  # binary rooted Newick
        rates = ast.literal_eval(stats['unrest_rates'])
        Q = np.zeros((4, 4))
        for r, (i, j) in zip(rates, pairs):
            Q[i, j] = r
        for i in range(4):
            Q[i, i] = -Q[i].sum()
        A = Q.T.copy()
        A[3, :] = 1.0
        pi = np.linalg.solve(A, np.array([0.0, 0.0, 0.0, 1.0]))
        Q_norm = Q / (-np.dot(pi, np.diag(Q)))

        if 'gamma' in stats:
            if scipy_gamma is None:
                continue
            alpha = float(stats['gamma'])
            bounds = [0.0] + [scipy_gamma.ppf(i / 4.0, alpha, scale=1.0 / alpha) for i in (1, 2, 3)] + [np.inf]
            rate_classes = []
            for lo, hi in zip(bounds[:-1], bounds[1:]):
                cdf_hi = 1.0 if np.isinf(hi) else scipy_gamma.cdf(hi, alpha + 1.0, scale=1.0 / alpha)
                cdf_lo = 0.0 if lo == 0.0 else scipy_gamma.cdf(lo, alpha + 1.0, scale=1.0 / alpha)
                rate_classes.append((4.0 * (cdf_hi - cdf_lo), 0.25))
        else:
            rate_classes = [(1.0, 1.0)]

        def mat_exp(M):
            if expm is not None:
                return expm(M)
            vals, vecs = np.linalg.eig(M)
            return np.real(vecs @ np.diag(np.exp(vals)) @ np.linalg.inv(vecs))

        n_sites = len(next(iter(seqs.values())))
        site_p = np.zeros(n_sites)
        for rate, weight in rate_classes:
            def prune(clade):
                if clade.is_terminal():
                    arr = np.zeros((n_sites, 4))
                    s = seqs[clade.name]
                    for idx_s, ch in enumerate(s):
                        arr[idx_s, base_idx[ch]] = 1.0
                    return arr
                acc = np.ones((n_sites, 4))
                for child in clade.clades:
                    P = mat_exp(Q_norm * (child.branch_length * rate))
                    acc *= prune(child) @ P.T
                return acc
            root_l = prune(tree.root)
            site_p += weight * (root_l @ pi)
        scipy_lnl = float(np.log(site_p).sum())
        assert float(stats['lnL']) == pytest.approx(scipy_lnl, abs=1e-5), (
            f'{model}: PhyRust={stats["lnL"]} vs SciPy={scipy_lnl}'
        )


def test_auto_full_model_selection_aa_and_nt(tmp_path):
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    aa_src = tmp_path / 'aa_auto_full.fa'
    aa_src.write_text(
        '>a\nARNDCQEGHILKMFPSTWYVARNDCQEGHILKMFPSTWYV\n'
        '>b\nVRNDCQEGHILKMFPSTWYVARNDCQEGHILKMFPSTWYV\n'
        '>c\nGYNDCQEGHILKMFPSTWYVLKMFPSTWYVARNDCQEGHI\n'
        '>d\nYYNDCQEGHILKMFPSTWYVLKMFPSTWYVARNDCQEGHL\n'
    )
    params = dict(datatype='aa', model='AUTO-FULL', support_method='abayes', mpi_np='2')
    assert not engine.validate(params, paths)
    subprocess.run(engine.command(exe, str(aa_src), params), check=True)
    stats = engine.parse_stats(engine.outputs(str(aa_src)))
    assert stats['selection_basis'] == 'guide-tree'
    assert stats['criterion'] == 'BIC'
    assert not stats['model'].startswith('AUTO-')
    models = {r['model'] for r in stats['models']}
    assert len(models) >= 25
    assert {'Q.PFAM+G4', 'MTREV+G4', 'CPREV+G4'} <= models
    assert any('+C10' in m for m in models) and any('+C20' in m for m in models)
    assert any('+R3' in m for m in models)

    dna_src = tmp_path / 'dna_auto_full.fa'
    dna_src.write_text(
        '>a\nACGTACGTACGTAAAACCCCGGGGTTTTACGTACGT\n'
        '>b\nACGTACGTACGTAAAACCCCGGGGTTTCACGTACGT\n'
        '>c\nTGCAACGTACGTGGGGCCCCAAAATTTTACGTACGA\n'
        '>d\nTGCAACGTACGTGGGGCCCCAAAATTTCACGTACGA\n'
    )
    dna_params = dict(datatype='nt', model='AUTO-FULL-AIC', support_method='0', mpi_np='2')
    assert not engine.validate(dna_params, paths)
    subprocess.run(engine.command(exe, str(dna_src), dna_params), check=True)
    dna_stats = engine.parse_stats(engine.outputs(str(dna_src)))
    assert dna_stats['selection_basis'] == 'guide-tree'
    assert dna_stats['criterion'] == 'AIC'
    assert len(dna_stats['models']) >= 28
    dna_models = {r['model'] for r in dna_stats['models']}
    assert {'TIM2+G4', 'TVM+G4', 'SYM+G4'} <= dna_models
    assert any('+I+R3' in m for m in dna_models)
    assert any('+R2' in r['model'] for r in dna_stats['models'])


def test_c60_and_em_weights_verified_against_iqtree(tmp_path):
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    aa_src = tmp_path / 'c60_test.fa'
    aa_src.write_text(
        '>a\nARNDCQEGHILKMFPSTWYVLLLLVVVVIIII\n'
        '>b\nVRNDCQEGHILKMFPSTWYVLLLLVVVVIIIL\n'
        '>c\nGYNDCQEGHILKMFPSTWYVLLLLVVVVIIIV\n'
        '>d\nYYNDCQEGHILKMFPSTWYVLLLLVVVVIILM\n'
    )
    # 1. LG+C60 exact cross-check against IQ-TREE 2 LG+FMIX{C60pi1..60}.
    subprocess.run([exe, str(aa_src), '--datatype', 'aa', '--model', 'LG+C60', '--no-signals'], check=True)
    outputs = engine.outputs(str(aa_src))
    stats_c60 = engine.parse_stats(outputs)
    assert stats_c60['mixture'] == 'C60'
    pr_c60 = float(stats_c60['lnL'])

    # 2. LG+C10+W must improve lnL over fixed LG+C10 and emit mixture_weights.
    subprocess.run([exe, str(aa_src), '--datatype', 'aa', '--model', 'LG+C10', '--no-signals'], check=True)
    pr_c10_fixed = float(engine.parse_stats(outputs)['lnL'])
    subprocess.run([exe, str(aa_src), '--datatype', 'aa', '--model', 'LG+C10+W', '--no-signals'], check=True)
    stats_w = engine.parse_stats(outputs)
    pr_c10_w = float(stats_w['lnL'])
    assert stats_w['mixture'] == 'C10+W'
    assert 'mixture_weights' in stats_w
    assert pr_c10_w > pr_c10_fixed + 1.0

    iqtree = ENGINES['iqtree'].executable({}, paths)
    if iqtree:
        # Cross-check LG+C60 exact likelihood on fixed tree.
        subprocess.run([exe, str(aa_src), '--datatype', 'aa', '--model', 'LG+C60', '--no-signals'], check=True)
        pr_c60 = float(engine.parse_stats(outputs)['lnL'])
        dat_file = ROOT / 'phyrust' / 'matrices' / 'c60.dat'
        weights = [line.split()[0] for line in dat_file.read_text(encoding='utf-8').splitlines() if line.strip()]
        fmix = ','.join(f'C60pi{i+1}:1:{w}' for i, w in enumerate(weights))
        prefix = str(tmp_path / 'iq_c60')
        subprocess.run(
            [iqtree, '-s', str(aa_src), '-m', f'LG+FMIX{{{fmix}}}',
             '-te', outputs.tree, '-blfix', '-pre', prefix, '-redo', '-quiet'],
            capture_output=True, text=True, check=True,
        )
        iq_txt = Path(prefix + '.iqtree').read_text(encoding='utf-8')
        iq_c60 = next(float(line.split(':')[1].split()[0]) for line in iq_txt.splitlines()
                      if line.startswith('Log-likelihood of the tree:'))
        assert pr_c60 == pytest.approx(iq_c60, abs=2e-3), f'LG+C60: PhyRust={pr_c60} vs IQ-TREE={iq_c60}'


def test_pmsf_and_sitefreq_verified_against_iqtree(tmp_path):
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    aa_src = tmp_path / 'pmsf_test.fa'
    aa_src.write_text(
        '>a\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK\n'
        '>b\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVD\n'
        '>c\nMKTAYVAKQRQISFVKSNFSRQLEERLGLIEVQVPILSRVGDGTQDNLTGAEKAVQVKVK\n'
        '>d\nMKTAYVAKQRQISFVKSNFSRQLEERLGLIEVQVPILSRVGDGTQDNLTGAEKAVQVKVD\n'
        '>e\nMRTAYVAKQRQITFVKSNFSRQLDERLGLIEVQVPILSRVGEGTQDNLTGAEKAVQVKIK\n'
    )
    params = dict(datatype='aa', model='LG+C20+G4+PMSF', support_method='abayes', mpi_np='2')
    assert not engine.validate(params, paths)
    subprocess.run(engine.command(exe, str(aa_src), params), check=True)
    outputs = engine.outputs(str(aa_src))
    stats = engine.parse_stats(outputs)
    assert stats['pmsf'] == 'true'
    assert stats['support_scale'] == 'fraction'
    sf_path = Path(str(aa_src) + '.phyrust.sitefreq')
    assert sf_path.is_file()
    sf_lines = [l for l in sf_path.read_text(encoding='utf-8').splitlines() if l.strip()]
    assert len(sf_lines) == 60
    pr_ll = float(stats['lnL'])
    alpha = float(stats['gamma'])

    # Reload exported .sitefreq via --sitefreq and verify identical likelihood.
    aa_copy = tmp_path / 'pmsf_reload.fa'
    aa_copy.write_text(aa_src.read_text(encoding='utf-8'), encoding='utf-8')
    subprocess.run(
        [exe, str(aa_copy), '--datatype', 'aa', '--model', 'LG+G4', '--sitefreq', str(sf_path), '--no-signals'],
        check=True,
    )
    reload_ll = float(engine.parse_stats(engine.outputs(str(aa_copy)))['lnL'])
    assert reload_ll == pytest.approx(pr_ll, abs=1e-2)

    iqtree = ENGINES['iqtree'].executable({}, paths)
    if iqtree:
        prefix = str(tmp_path / 'iq_pmsf')
        subprocess.run(
            [iqtree, '-s', str(aa_src), '-m', f'LG+G4{{{alpha:.8f}}}',
             '-fs', str(sf_path), '-te', outputs.tree, '-blfix', '-pre', prefix, '-redo', '-quiet'],
            capture_output=True, text=True, check=True,
        )
        iq_txt = Path(prefix + '.iqtree').read_text(encoding='utf-8')
        iq_ll = next(float(line.split(':')[1].split()[0]) for line in iq_txt.splitlines()
                     if line.startswith('Log-likelihood of the tree:'))
        assert pr_ll == pytest.approx(iq_ll, abs=1e-3), f'PMSF: PhyRust={pr_ll} vs IQ-TREE={iq_ll}'


def test_greedy_partition_merging_cli(tmp_path):
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    at_a = 'AAATTTAAATAAATTTTAAA' * 2
    at_b = 'AAATTTAAATAAATTTTAAA' * 2
    at_c = 'AAATTTAAATAAATTTTATT' * 2
    at_d = 'AAATTTAAATAAATTTTATT' * 2
    gc_a = 'CCCGGGCCCGCCCGGGGCCC' * 2
    gc_b = 'CCCGGGCCCGCCCGGGGCCG' * 2
    gc_c = 'GGGCCCGGGCGGGCCCCGGG' * 2
    gc_d = 'GGGCCCGGGCGGGCCCCGGC' * 2
    dna_src = tmp_path / 'merge_test.fa'
    dna_src.write_text(
        f'>a\n{at_a}{at_a}{gc_a}\n>b\n{at_b}{at_b}{gc_b}\n'
        f'>c\n{at_c}{at_c}{gc_c}\n>d\n{at_d}{at_d}{gc_d}\n',
        encoding='utf-8',
    )
    parts_file = tmp_path / 'parts.txt'
    parts_file.write_text(
        'AUTO-FULL, g1 = 1-40\nAUTO-FULL, g2 = 41-80\nAUTO-FULL, g3 = 81-120\n',
        encoding='utf-8',
    )
    params = dict(
        datatype='nt', model='PARTITIONED', phyrust_partitions=str(parts_file),
        phyrust_proportional=True, phyrust_merge=True, support_method='0', mpi_np='2',
    )
    assert not engine.validate(params, paths)
    subprocess.run(engine.command(exe, str(dna_src), params), check=True)
    stats = engine.parse_stats(engine.outputs(str(dna_src)))
    assert stats['partition_merge'] == 'greedy-bic'
    assert int(stats['initial_partitions']) == 3
    assert int(stats['merged_partitions']) == 2
    assert float(stats['merge_bic_after']) < float(stats['merge_bic_before'])
    scheme = Path(str(dna_src) + '.phyrust.best_scheme.txt')
    assert scheme.is_file()
    scheme_lines = [l for l in scheme.read_text(encoding='utf-8').splitlines() if l.strip()]
    assert len(scheme_lines) == 2


def test_gcf_verified_against_iqtree(tmp_path):
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    # 5-taxon 4-locus alignment:
    # locus1, locus2 support ((a,b),(c,d),e);
    # locus3 supports ((a,c),(b,d),e) (discordant);
    # locus4 has taxon e all-gaps (missing taxon, still decisive for (a,b)|(c,d)!).
    l1 = dict(a='AAAAAACCCC', b='AAAAAACCCC', c='GGGGGGTTTT', d='GGGGGGTTTT', e='GGGGGGAAAA')
    l2 = dict(a='TTTTTTGGGG', b='TTTTTTGGGG', c='CCCCCCAAAA', d='CCCCCCAAAA', e='CCCCCCTTTT')
    l3 = dict(a='AAAAAACCCC', b='GGGGGGTTTT', c='AAAAAACCCC', d='GGGGGGTTTT', e='GGGGGGAAAA')
    l4 = dict(a='AAAAAACCCC', b='AAAAAACCCC', c='GGGGGGTTTT', d='GGGGGGTTTT', e='----------')
    dna_src = tmp_path / 'gcf_test.fa'
    dna_src.write_text(
        ''.join(f'>{t}\n{l1[t]}{l2[t]}{l3[t]}{l4[t]}\n' for t in ('a', 'b', 'c', 'd', 'e')),
        encoding='utf-8',
    )
    parts_file = tmp_path / 'gcf_parts.txt'
    parts_file.write_text(
        'JC69, l1 = 1-10\nJC69, l2 = 11-20\nJC69, l3 = 21-30\nJC69, l4 = 31-40\n',
        encoding='utf-8',
    )
    params = dict(
        datatype='nt', model='PARTITIONED', phyrust_partitions=str(parts_file),
        phyrust_gcf=True, support_method='0', mpi_np='2',
    )
    assert not engine.validate(params, paths)
    subprocess.run(engine.command(exe, str(dna_src), params), check=True)
    outputs = engine.outputs(str(dna_src))
    stats = engine.parse_stats(outputs)
    assert int(stats['gcf_loci']) == 4
    loci_trees = Path(str(dna_src) + '.phyrust.loci.treefile')
    assert loci_trees.is_file()
    assert len([l for l in loci_trees.read_text(encoding='utf-8').splitlines() if l.strip()]) == 4
    assert 'signals' in stats and len(stats['signals']) == 2
    for row in stats['signals']:
        assert 'gCF' in row and 'gDF1' in row and 'gDF2' in row and 'gDFP' in row and 'gN' in row
        assert row['gN'] >= 3
        assert row['gCF'] + row['gDF1'] + row['gDF2'] + row['gDFP'] == pytest.approx(100.0, abs=1e-3)

    iqtree = ENGINES['iqtree'].executable({}, paths)
    if iqtree:
        prefix = str(tmp_path / 'iq_gcf')
        subprocess.run(
            [iqtree, '-t', outputs.tree, '--gcf', str(loci_trees), '--prefix', prefix, '-redo', '-quiet'],
            capture_output=True, text=True, check=True,
        )
        stat_path = Path(prefix + '.cf.stat')
        iq_rows = []
        for line in stat_path.read_text(encoding='utf-8').splitlines():
            if not line.strip() or line.startswith('#') or line.startswith('ID'):
                continue
            cols = line.split('\t')
            iq_rows.append((float(cols[1]), float(cols[3]), float(cols[5]), float(cols[7]), int(cols[9])))
        pr_rows = sorted(
            (r['gCF'], sorted((r['gDF1'], r['gDF2'])), r['gDFP'], r['gN'])
            for r in stats['signals']
        )
        iq_norm = sorted((cf, sorted((d1, d2)), dfp, gn) for cf, d1, d2, dfp, gn in iq_rows)
        assert len(pr_rows) == len(iq_norm)
        for pr, iq in zip(pr_rows, iq_norm):
            assert pr[0] == pytest.approx(iq[0], abs=0.05), f'gCF {pr} vs {iq}'
            assert pr[1][0] == pytest.approx(iq[1][0], abs=0.05), f'gDF {pr} vs {iq}'
            assert pr[1][1] == pytest.approx(iq[1][1], abs=0.05), f'gDF {pr} vs {iq}'
            assert pr[2] == pytest.approx(iq[2], abs=0.05), f'gDFP {pr} vs {iq}'
            assert pr[3] == iq[3], f'gN {pr} vs {iq}'


def test_asr_verified_against_iqtree(tmp_path):
    from Bio import Phylo

    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    def parse_state(path):
        rows = {}
        for line in Path(path).read_text(encoding='utf-8').splitlines():
            if not line.strip() or line.startswith('#') or line.startswith('Node\t'):
                continue
            cols = line.split('\t')
            rows[(cols[0], int(cols[1]))] = [float(x) for x in cols[3:]]
        return rows

    def node_signatures(nwk_path):
        t = Phylo.read(str(nwk_path), 'newick')
        all_tips = {c.name for c in t.get_terminals()}
        sigs = {}
        for c in t.get_nonterminals():
            if not c.name:
                continue
            parts = []
            child_tips = set()
            for ch in c.clades:
                s = frozenset(x.name for x in ch.get_terminals())
                parts.append(s)
                child_tips |= s
            rem = frozenset(all_tips - child_tips)
            if rem:
                parts.append(rem)
            sigs[frozenset(parts)] = c.name
        return sigs

    iqtree = ENGINES['iqtree'].executable({}, paths)
    cases = [
        ('dna', 'nt', 'JC69+G4',
         '>a\nACGTACGTAAAACCCC\n>b\nACGTACGTAAGACCCC\n>c\nTGCAACGTGGGGCCCC\n>d\nTGCAACGTGGGGCCCT\n>e\nTTCAACGTGGGGTTCT\n'),
        ('aa', 'aa', 'LG+G4',
         '>a\nMKTAYIAKQRQISFV\n>b\nMKTAYIAKQRQISFD\n>c\nMKTAYVAKQRQISFV\n>d\nMKTAYVAKQRQISFD\n>e\nMRTAYVAKQRQITFV\n'),
    ]
    for tag, dt, model, fa in cases:
        src = tmp_path / f'{tag}_asr.fa'
        src.write_text(fa, encoding='utf-8')
        params = dict(datatype=dt, model=model, phyrust_asr=True, support_method='0', mpi_np='2')
        assert not engine.validate(params, paths)
        subprocess.run(engine.command(exe, str(src), params), check=True)
        outputs = engine.outputs(str(src))
        stats = engine.parse_stats(outputs)
        assert int(stats['asr_nodes']) == 3
        state_file = Path(str(src) + '.phyrust.state')
        asr_fa = Path(str(src) + '.phyrust.asr.fa')
        asr_tree = Path(str(src) + '.phyrust.asr.treefile')
        assert state_file.is_file() and asr_fa.is_file() and asr_tree.is_file()
        if iqtree:
            alpha = float(stats['gamma'])
            base = model.split('+')[0]
            pre = str(tmp_path / f'iq_asr_{tag}')
            subprocess.run(
                [iqtree, '-s', str(src), '-m', f'{base}+G4{{{alpha:.8f}}}',
                 '-te', outputs.tree, '-blfix', '-asr', '-pre', pre, '-redo', '-quiet'],
                capture_output=True, text=True, check=True,
            )
            pr_sigs = node_signatures(asr_tree)
            iq_sigs = node_signatures(pre + '.treefile')
            pr_st = parse_state(state_file)
            iq_st = parse_state(pre + '.state')
            n_sites = len(fa.splitlines()[1])
            for sig, pr_name in pr_sigs.items():
                iq_name = iq_sigs[sig]
                for site in range(1, n_sites + 1):
                    assert pr_st[(pr_name, site)] == pytest.approx(iq_st[(iq_name, site)], abs=1e-4)


def test_ml_frequencies_fo_dna_and_protein(tmp_path):
    """+FO optimizes equilibrium frequencies by ML and matches IQ-TREE 2."""
    import re
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')
    assert 'GTR+FO+G4' in engine.models('nt')
    assert 'LG+FO+G4' in engine.models('aa')
    assert 'LGWAG+FO' not in engine.models('aa')
    assert 'JC69+FO' not in engine.models('nt')

    iqtree = ENGINES['iqtree'].executable({}, paths)

    dna = tmp_path / 'dna_fo.fa'
    dna.write_text(
        '>t1\n' + 'ACGTACGTAAAACCCCGGGGTTTTACGTACGT' * 4 + '\n'
        '>t2\n' + 'ACGTACGTAAGACCCCGGAGTTTTACGTACGA' * 4 + '\n'
        '>t3\n' + 'ACATACGTAAAACCCCGAAGTTTCACGTACGT' * 4 + '\n'
        '>t4\n' + 'TGCAACGTGGGGCCCCTTAATTTTGCATACGT' * 4 + '\n'
        '>t5\n' + 'TGCAACGTGGGGCCCTTTAATTTCGCATACGA' * 4 + '\n',
        encoding='utf-8',
    )
    ll_emp = None
    ll_fo = None
    for model in ('GTR+G4', 'GTR+FO+G4'):
        params = dict(datatype='nt', model=model, support_method='0', mpi_np='2')
        assert not engine.validate(params, paths)
        subprocess.run(engine.command(exe, str(dna), params), check=True)
        stats = engine.parse_stats(engine.outputs(str(dna)))
        assert stats['model'] == model
        if model == 'GTR+G4':
            ll_emp = float(stats['lnL'])
        else:
            ll_fo = float(stats['lnL'])
    assert ll_fo >= ll_emp - 1e-4

    aa = tmp_path / 'aa_fo.fa'
    aa.write_text(
        '>a\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ\n'
        '>b\nMKTAYIAKQRQISFVKSQFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ\n'
        '>c\nMKTAYVAKQRQISFVKSQFSRQLEERLGLIDVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRK\n'
        '>d\nMRTAYVAKQRQISFVKSQFSRQLEERLGLIDVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFDVVHSLAKWKRK\n'
        '>e\nMRTAYVAKQRQITFVKSHFSRQLEDRLGLIDVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFDVVHSLAQWKRK\n',
        encoding='utf-8',
    )
    subprocess.run(engine.command(exe, str(aa), dict(datatype='aa', model='LG+F+G4', support_method='0', mpi_np='2')), check=True)
    ll_aa_f = float(engine.parse_stats(engine.outputs(str(aa)))['lnL'])
    subprocess.run(engine.command(exe, str(aa), dict(datatype='aa', model='LG+FO+G4', support_method='0', mpi_np='2')), check=True)
    ll_aa_fo = float(engine.parse_stats(engine.outputs(str(aa)))['lnL'])
    assert ll_aa_fo >= ll_aa_f - 1e-4
    if iqtree:
        pre = str(tmp_path / 'iq_aa_fo')
        subprocess.run(
            [iqtree, '-s', str(aa), '-m', 'LG+FO+G4', '-te', engine.outputs(str(aa)).tree,
             '-pre', pre, '-redo', '-quiet'],
            capture_output=True, text=True, check=True,
        )
        txt = Path(pre + '.iqtree').read_text(encoding='utf-8')
        m = re.search(r'Log-likelihood of the tree:\s*([-\d.]+)', txt)
        assert m is not None
        iq_ll = float(m.group(1))
        assert ll_aa_fo >= iq_ll - 5e-2
        assert abs(ll_aa_fo - iq_ll) < 0.2


def test_ufboot_dna_protein_and_pmsf(tmp_path):
    """UFBoot (--support ufb) produces 1000 RELL trees, high true-clade support, and works on PMSF."""
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    # Contract: ufb allowed on DNA/AA/PMSF, rejected on UNREST.
    assert not engine.validate(
        dict(datatype='nt', model='GTR+FO+G4', support_method='ufb',
             bootstrap_replicates='1000', mpi_np='2', phyrust_path=__file__),
        paths,
    )
    assert engine.validate(
        dict(datatype='nt', model='UNREST+G4', support_method='ufb',
             bootstrap_replicates='1000', mpi_np='2', phyrust_path=__file__),
        paths,
    )

    dna = tmp_path / 'ufb_dna.fa'
    dna.write_text(
        '>a\nAAAAAAAAAAAAAAAACCCCCCCCCCCCCCCCGGGGGGGGGGGGGGGG\n'
        '>b\nAAAAAAAAAAAAAAAACCCCCCCCCCCCCCCCGGGGGGGGGGGGGGGG\n'
        '>c\nTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAAAACCCCCCCCCCCCCC\n'
        '>d\nTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAAAACCCCCCCCCCCCCC\n'
        '>e\nGGGGGGGGGGGGGGGGTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAA\n'
        '>f\nGGGGGGGGGGGGGGGGTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAA\n',
        encoding='utf-8',
    )
    params = dict(datatype='nt', model='GTR+G4', support_method='ufb',
                  bootstrap_replicates='1000', mpi_np='2')
    subprocess.run(engine.command(exe, str(dna), params), check=True)
    outputs = engine.outputs(str(dna))
    stats = engine.parse_stats(outputs)
    assert stats['support_method'] == 'ufb'
    assert int(stats['bootstrap']) == 1000
    assert int(stats['ufboot_trees']) >= 3
    assert float(stats['ufboot_corr']) >= 0.90
    boot_list = list(Phylo.parse(outputs.boot_trees, 'newick'))
    assert len(boot_list) == 1000
    tree = Phylo.read(outputs.tree, 'newick')
    confs = [float(n.confidence) for n in tree.get_nonterminals() if n.confidence is not None]
    assert len(confs) == 3 and all(c >= 95.0 for c in confs)

    # PMSF + UFBoot in one command.
    aa = tmp_path / 'ufb_pmsf.fa'
    aa.write_text(
        '>a\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNL\n'
        '>b\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNL\n'
        '>c\nWWWWWWWWWWWWWWWWYYYYYYYYYYYYYYYYFFFFFFFFFFFFFFFF\n'
        '>d\nWWWWWWWWWWWWWWWWYYYYYYYYYYYYYYYYFFFFFFFFFFFFFFFF\n'
        '>e\nDDDDDDDDDDDDDDDDEEEEEEEEEEEEEEEEKKKKKKKKKKKKKKKK\n'
        '>f\nDDDDDDDDDDDDDDDDEEEEEEEEEEEEEEEEKKKKKKKKKKKKKKKK\n',
        encoding='utf-8',
    )
    pmsf_params = dict(datatype='aa', model='LG+C10+G4+PMSF', support_method='ufb',
                       bootstrap_replicates='500', mpi_np='2')
    assert not engine.validate(dict(pmsf_params, phyrust_path=__file__), paths)
    subprocess.run(engine.command(exe, str(aa), pmsf_params), check=True)
    p_out = engine.outputs(str(aa))
    p_stats = engine.parse_stats(p_out)
    assert p_stats['pmsf'] == 'true' and p_stats['support_method'] == 'ufb'
    assert int(p_stats['bootstrap']) == 500
    assert len(list(Phylo.parse(p_out.boot_trees, 'newick'))) == 500
    p_tree = Phylo.read(p_out.tree, 'newick')
    p_confs = [float(n.confidence) for n in p_tree.get_nonterminals() if n.confidence is not None]
    assert len(p_confs) == 3 and all(c >= 95.0 for c in p_confs)


def test_dual_shalrt_ufb_evaluate_test_trees_and_extended_models(tmp_path):
    """Verify SH-aLRT+UFBoot dual labels, --seed, --tree/--evaluate, --test-trees, new DNA models, and --matrix."""
    engine = ENGINES['phyrust']
    paths = AppPaths(str(ROOT), str(tmp_path))
    exe = engine.executable({}, paths)
    if not exe:
        pytest.skip('build PhyRust into bin/ first')

    # Verify model catalog includes new reversible DNA models, +I+R, and CUSTOM.
    nt_models = set(engine.models('nt'))
    for m in ('K81+G4', 'K81UF+FO+G4', 'TIM2+G4', 'TIM3+I+R3', 'TVM+FO+I+G4', 'SYM+R4', 'GTR+I+R4'):
        assert m in nt_models
    assert 'CUSTOM+G4' in engine.models('aa')

    dna = tmp_path / 'ext.fa'
    dna.write_text(
        '>a\nAAAAAAAAAAAAAAAACCCCCCCCCCCCCCCCGGGGGGGGGGGGGGGG\n'
        '>b\nAAAAAAAAAAAAAAAACCCCCCCCCCCCCCCCGGGGGGGGGGGGGGGA\n'
        '>c\nTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAAAACCCCCCCCCCCCCC\n'
        '>d\nTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAAAACCCCCCCCCCCCCG\n'
        '>e\nGGGGGGGGGGGGGGGGTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAA\n'
        '>f\nGGGGGGGGGGGGGGGGTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAT\n',
        encoding='utf-8',
    )
    # 1. Dual SH-aLRT + UFBoot + --seed under TIM2+G4.
    params = dict(datatype='nt', model='TIM2+G4', support_method='sh-alrt+ufb',
                  bootstrap_replicates='500', phyrust_seed='77', mpi_np='2')
    assert not engine.validate(dict(params, phyrust_path=__file__), paths)
    subprocess.run(engine.command(exe, str(dna), params), check=True)
    outputs = engine.outputs(str(dna))
    nwk = Path(outputs.tree).read_text(encoding='utf-8').strip()
    assert '/' in nwk
    stats = engine.parse_stats(outputs)
    assert stats['support_method'] == 'sh-alrt+ufb' and stats['seed'] == '77'

    # 2. Fixed-tree evaluation (--tree --evaluate) + user topology test set (--test-trees).
    t_fixed = tmp_path / 'fixed.nwk'
    t_fixed.write_text(nwk + '\n', encoding='utf-8')
    t_bad = nwk.replace('a:', '__X__:').replace('c:', 'a:').replace('__X__:', 'c:')
    t_set = tmp_path / 'cands.nwk'
    t_set.write_text(nwk + '\n' + t_bad + '\n', encoding='utf-8')
    eval_params = dict(datatype='nt', model='TVM+I+R2', support_method='0',
                       phyrust_tree=str(t_fixed), phyrust_evaluate=True,
                       phyrust_test_trees=str(t_set), mpi_np='2')
    assert not engine.validate(dict(eval_params, phyrust_path=__file__), paths)
    subprocess.run(engine.command(exe, str(dna), eval_params), check=True)
    eval_stats = engine.parse_stats(outputs)
    assert eval_stats['evaluated_tree'] == 'true'
    assert int(eval_stats['tested_trees']) == 2
    assert len(eval_stats['topology_tests']) == 2
    assert eval_stats['topology_tests'][0]['p_AU'] > eval_stats['topology_tests'][1]['p_AU']

    # 3. Custom PAML matrix (--matrix) matches embedded LG exactly.
    aa = tmp_path / 'aa_custom.fa'
    aa.write_text(
        '>a\nMKTAYIAKQRQISFV\n>b\nMKTAYIAKQRQISFD\n>c\nMKTAYVAKQRQISFV\n>d\nMKTAYVAKQRQISFD\n',
        encoding='utf-8',
    )
    lg_dat = ROOT / 'phyrust' / 'matrices' / 'lg.dat'
    subprocess.run(engine.command(exe, str(aa), dict(datatype='aa', model='LG+G4', support_method='0', mpi_np='1')), check=True)
    ll_lg = float(engine.parse_stats(engine.outputs(str(aa)))['lnL'])
    cust_params = dict(datatype='aa', model='CUSTOM+G4', phyrust_matrix=str(lg_dat), support_method='0', mpi_np='1')
    assert not engine.validate(dict(cust_params, phyrust_path=__file__), paths)
    subprocess.run(engine.command(exe, str(aa), cust_params), check=True)
    ll_cust = float(engine.parse_stats(engine.outputs(str(aa)))['lnL'])
    assert ll_cust == pytest.approx(ll_lg, abs=1e-7)

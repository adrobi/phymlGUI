from pathlib import Path

import pytest
from Bio import Phylo

from datasets import synthetic
from phyml_core.paths import AppPaths
from phyml_core.runner import PipelineRunner


@pytest.mark.parametrize('engine,model,support', [
    ('raxml', 'GTR+G', 'bootstrap'), ('raxml', 'JC', '0'), ('iqtree', 'MFP', 'both')])
def test_real_engine_and_safe_rerun(tmp_path, binaries, synthetic, engine, model, support):
    if not binaries[engine]:
        pytest.skip(engine + ' missing')
    params = {'engine': engine, engine + '_path': binaries[engine], 'model': model, 'mpi_np': '1',
              'support_method': support, 'bootstrap_replicates': '10'}
    paths = AppPaths(app_dir=str(tmp_path), data_dir=str(tmp_path))
    def run():
        result = PipelineRunner(params, str(synthetic['aligned']), paths).run()
        assert result.success, result.files
        return result.files[0]
    first = run()
    assert all(first.stats[k] for k in ('AIC', 'AICc', 'BIC', 'lnL', 'k', 'model'))
    assert len(Phylo.read(first.tree, 'newick').get_terminals()) == 8
    if support == 'both':
        assert first.stats['models']
        assert '/' in Path(first.tree).read_text()
    if support == 'bootstrap':
        assert first.tree.endswith('.raxml.support')
    before = Path(first.tree).read_bytes()
    assert first.tree != run().tree
    assert Path(first.tree).read_bytes() == before


def test_tbe_and_seed(tmp_path, binaries, synthetic):
    if not binaries['raxml']:
        pytest.skip('RAxML-NG missing')
    params = dict(engine='raxml', raxml_path=binaries['raxml'], model='GTR+G', mpi_np='1',
                  support_method='bootstrap', bootstrap_replicates='10', raxml_start='pars',
                  raxml_count='2', raxml_seed='42', raxml_metric='tbe', raxml_search='classic')
    paths = AppPaths(app_dir=str(tmp_path), data_dir=str(tmp_path))
    result = PipelineRunner(params, str(synthetic['aligned']), paths).run()
    assert result.success, result.files
    assert result.files[0].tree.endswith('.raxml.supportTBE')
    tree = Phylo.read(result.files[0].tree, 'newick')
    supports = [cl.confidence for cl in tree.get_nonterminals() if cl.confidence is not None]
    assert supports and all(0 <= s <= 1 for s in supports)


@pytest.mark.parametrize('engine,precision', [('phyml', 5), ('iqtree', 4), ('raxml', 6)])
def test_fixed_jc69_quartet(engine, precision, tmp_path, binaries):
    """Independently sum over all 16 ancestral state pairs at every site."""
    import math
    import subprocess
    from phyml_core.engines import ENGINES
    if not binaries[engine]:
        pytest.skip(engine + ' missing')
    seqs = ['AACCGGTTACGTATCATGTAAAAT', 'AACCGGTGACGTATCATGTCAAAT',
            'AACCGGTTACGTATCATGGATAAT', 'ACTCGGTTACGTATCATGTAAACT']
    def p(i, j, t):
        return .25 + ((i == j) - .25) * math.exp(-4*t/3)
    def site(a, b, c, d):
        return math.log(sum(.25 * p(i, a, .1) * p(i, b, .07) * p(i, j, .03) *
                            p(j, c, .04) * p(j, d, .11) for i in 'ACGT' for j in 'ACGT'))
    expected = sum(site(*column) for column in zip(*seqs))
    (tmp_path/'tree.nwk').write_text('(A:0.1,B:0.07,(C:0.04,D:0.11):0.03);\n')
    path = tmp_path/'x.phy'
    path.write_text('4 24\n' + ''.join(f'{name} {s}\n' for name,s in zip('ABCD', seqs)))
    args = {
        'phyml': '-i x.phy -u tree.nwk -m JC69 -o n -c 1 -b 0 --no_memory_check',
        'iqtree': '-s x.phy -m JC -te tree.nwk -blfix -T 1 --prefix x_iqtree',
        'raxml': '--evaluate --msa x.phy --model JC --tree tree.nwk --opt-model off --opt-branches off --threads 1 --prefix x.phy'
    }
    subprocess.run([binaries[engine], *args[engine].split()], check=True, cwd=tmp_path, timeout=60)
    parser = ENGINES[engine]
    stats = parser.parse_stats(parser.outputs(str(path)))
    assert float(stats['lnL']) == pytest.approx(expected, abs=.51 * 10**-precision)

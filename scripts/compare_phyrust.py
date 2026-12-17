"""Small synthetic JC69 comparison, not a platform benchmark. Run from the repository."""
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from Bio import Phylo

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'tests' / 'e2e')]
from dataset_gen import make_dataset
from phyml_core.engines import ENGINES
from phyml_core.utils import exe_name
from phyml_ui.tree_viewer import tree_splits


def compare(folder):
    names, seqs, _ = make_dataset()
    alignment = '8 600\n' + ''.join(f'{n} {s}\n' for n, s in zip(names, seqs))
    commands = {
        'phyrust': ['phyrust', 'x.phy', '--model', 'JC69'],
        'phyml': ['phyml', '-i', 'x.phy', '-m', 'JC69', '-c', '1', '-b', '0', '--no_memory_check'],
        'iqtree': ['iqtree2', '-s', 'x.phy', '-m', 'JC', '-T', '1', '--prefix', 'x_iqtree', '-seed', '42'],
        'raxml': ['raxml-ng', '--search', '--msa', 'x.phy', '--model', 'JC', '--tree', 'pars{1}',
                  '--threads', '1', '--seed', '42', '--prefix', 'x.phy'],
    }
    reference = None
    print('Engine\tlnL\tRF vs PhyRust\tmax |Δpatristic|\ttotal length\tseconds')
    for key, (exe, *args) in commands.items():
        cwd = folder / key
        cwd.mkdir()
        (cwd / 'x.phy').write_text(alignment)
        start = time.perf_counter()
        run = subprocess.run([ROOT / 'bin' / exe_name(exe), *args], cwd=cwd,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        elapsed = time.perf_counter() - start
        if run.returncode:
            raise RuntimeError(run.stdout.decode(errors='replace')[-1000:])
        engine = ENGINES[key]
        files = engine.outputs(str(cwd / 'x.phy'))
        tree = Phylo.read(files.tree, 'newick')
        if set(names) != {tip.name for tip in tree.get_terminals()}:
            raise ValueError(f'{key}: inconsistent taxa')
        if reference is None:
            reference = tree
        rf = len(tree_splits(tree) ^ tree_splits(reference))
        diff = max(abs(tree.distance(a, b) - reference.distance(a, b))
                   for a, b in itertools.combinations(names, 2))
        print(key, engine.parse_stats(files)['lnL'], rf, f'{diff:.7f}',
              f'{tree.total_branch_length():.7f}', f'{elapsed:.4f}', sep='\t')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as work:
        compare(Path(work))

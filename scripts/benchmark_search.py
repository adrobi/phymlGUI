"""One-thread Linux comparison on simulated alignments with known splits."""
import argparse
import csv
import re
import subprocess
from pathlib import Path

import numpy as np
from Bio import Phylo
from validate_phyrust import rescore, simulate, splits

ROOT = Path(__file__).resolve().parents[1]
TOOLS = {
    'iqtree2': (['-s', 'input.fa', '-m', 'JC', '-T', '1', '-seed', '42', '-redo'], 'input.fa.treefile'),
    'raxml-ng': (['--search', '--msa', 'input.fa', '--model', 'JC', '--tree', 'pars{1}',
                  '--threads', '1', '--seed', '42', '--redo'], 'input.fa.raxml.bestTree'),
    'phyrust': (['input.fa', '--model', 'JC69', '--search', 'SPR', '--threads', '1'],
                'input.fa.phyrust.treefile'),
}


def measure(folder, tool, n, seed, sites, length):
    work = folder / f'{tool}-{n}-{seed}'
    work.mkdir(parents=True, exist_ok=True)
    rows, truth = simulate(n, sites, seed, 0, 0, length)
    order = np.random.default_rng(seed).permutation(list(rows))
    (work/'input.fa').write_text(''.join(f'>{k}\n' + bytes(np.array(list('ACGT'), 'S1')[rows[k]]).decode() + '\n'
                                       for k in order))
    args, output = TOOLS[tool]
    with (work/'run.log').open('w') as log:
        subprocess.run(['/usr/bin/time', '-f', '%e %M', '-o', 'cost', ROOT/'bin'/tool, *args],
                       cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=1800)
    seconds, rss = (work/'cost').read_text().split()
    tree = Phylo.read(work/output, 'newick')
    if sorted(rows) != sorted(t.name for t in tree.get_terminals()):
        raise ValueError('leaf mismatch')
    score = rescore(rows, tree, dict(frequencies='[0.25,0.25,0.25,0.25]', rates='[1,1,1,1,1,1]'))
    rf = len(splits(tree) ^ splits(truth))
    if tool == 'phyrust':
        stats = (work/'input.fa.phyrust.stats').read_text()
        ln = float(re.search('^lnL=(.*)$', stats, re.M)[1])
        if not abs(score-ln) < 1e-4:
            raise ValueError((score, ln))
    return dict(tool=tool, taxa=n, sites=sites, seed=seed, seconds=seconds, peak_KiB=rss,
                lnL=score, rf=rf, normalized_rf=rf/(2*n-6))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('tools', nargs='+', choices=TOOLS)
    parser.add_argument('--stress', action='store_true', help='100 taxa, 100 sites, longer branches')
    args = parser.parse_args()
    sizes, sites, length = ((100,), 100, .08) if args.stress else ((100, 250, 500), 300, .04)
    args.folder.mkdir(parents=True, exist_ok=True)
    for tool in args.tools:
        with (args.folder/(tool+'.csv')).open('w') as stream:
            for n in sizes:
                for seed in (71, 72):
                    row = measure(args.folder, tool, n, seed, sites, length)
                    if stream.tell() == 0:
                        writer = csv.DictWriter(stream, fieldnames=row, lineterminator='\n')
                        writer.writeheader()
                    writer.writerow(row)
                    stream.flush()
                    print(row, flush=True)

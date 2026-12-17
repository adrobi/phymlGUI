"""Cross-check full, uncollapsed trees, matching data and fitted AA+G4 likelihoods."""
import csv
import hashlib
import re
import sys
from pathlib import Path

from Bio import Phylo, SeqIO
import numpy as np
from check_scale import splits
from panel7 import AA, rescore


def read_fit(path, engine):
    if engine == 'iq':
        report = (path/'result.iqtree').read_text()
        score = re.search(r'Log-likelihood of the tree: ([-.0-9]+)', report)[1]
        alpha = re.search(r'Gamma shape alpha: ([.0-9]+)', report)[1]
        return path/'result.treefile', score, alpha
    if engine == 'rax':
        report = (path/'result.raxml.log').read_text()
        score = re.search(r'Final LogLikelihood: ([-.0-9]+)', report)[1]
        alpha = re.search(r'G4m\{([.0-9]+)', (path/'result.raxml.bestModel').read_text())[1]
        return path/'result.raxml.bestTree', score, alpha
    stats = dict(line.split('=', 1) for line in (path/'in.fa.phyrust.stats').read_text().splitlines())
    return path/'in.fa.phyrust.treefile', stats['lnL'], stats['gamma']


def check(folder, model, n):
    raw = (folder/'input.fa').read_bytes()
    rows = {r.id: np.array([AA.index(c) for c in str(r.seq)])
            for r in SeqIO.parse(folder/'input.fa', 'fasta')}
    assert len(rows) == n and all(len(row) == 128 for row in rows.values())
    labels = {key: i for i, key in enumerate(rows)}
    truth = splits(Phylo.read(folder/'truth.nwk', 'newick'), labels)
    stats = dict(line.split('=', 1) for line in
                 (folder/'new/in.fa.phyrust.stats').read_text().splitlines())
    assert stats['model'] == model + '+G4'
    reference = None
    for engine in ['new', 'old', 'iq', 'rax']:
        path = folder/engine
        assert (path/'in.fa').read_bytes() == raw
        tree_path, score, alpha = read_fit(path, engine)
        if engine == 'new':
            reference = tree_path.read_bytes(), score, alpha
        if engine == 'old':
            assert reference == (tree_path.read_bytes(), score, alpha)
        tree = Phylo.read(tree_path, 'newick')
        rf = len(splits(tree, labels) ^ truth)
        value = rescore(tree, rows, model+'+G4', dict(stats, gamma=alpha), '')
        error = abs(value-float(score))
        # External programs round alpha and branch lengths in reports.
        if not error < (0.001 if engine in ('old', 'new') else 0.1):
            raise ValueError((folder, engine, score, value, error))
        elapsed, rss = (path/'cost').read_text().split()
        yield dict(model=model+'+G4', taxa=n, sites=128, engine=engine,
                   seconds=elapsed, peak_KiB=rss, RF=rf, nRF=rf/(2*n-6),
                   lnL=score, alpha=alpha, abs_error=error,
                   sha256=hashlib.sha256(raw).hexdigest())


if __name__ == '__main__':
    root = Path(sys.argv[1])
    writer = None
    for size in map(int, sys.argv[2:] or [1000, 2500, 5000]):
        for name in ['LG', 'WAG']:
            for row in check(root/(name+str(size)), name, size):
                if writer is None:
                    writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)

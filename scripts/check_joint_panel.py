"""Check the joint-rates panel. Run with OPENBLAS_NUM_THREADS=1."""
import csv
import hashlib
from pathlib import Path
import re
import sys
import numpy as np
from Bio import Phylo, SeqIO
from panel7 import AA, rescore, splits
from validate_performance import read_fit


def verify(d, n, current):
    source = d / f'{n}.fa'
    rows = {r.id: np.array([AA.index(c) for c in str(r.seq)])
            for r in SeqIO.parse(source, 'fasta')}
    assert len(rows)==n
    truth = Phylo.read(d/f'{n}.nwk', 'newick')
    iq = Phylo.read(d/'iq'/f'{n}.treefile', 'newick')
    report = (d/'iq'/f'{n}.iqtree').read_text()
    assert 'Model of substitution: POISSON+I+G4' in report
    result = dict(taxa=n, sites=len(next(iter(rows.values()))),
                  sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    trees = {}
    for key, folder in [('old', 'old'), ('new', current)]:
        path = d/folder
        assert source.read_bytes()==(path/source.name).read_bytes()
        stats, t = read_fit(path, str(n))
        assert stats['model']=='POISSON+I+G4'
        trees[key] = t
        for field in ('lnL','gamma','pinv'):
            result[key+'_'+field] = float(stats[field])
        wall, rss = (path/f'{n}.cost').read_text().split()
        result[key+'_seconds'] = float(wall)
        result[key+'_KiB'] = int(rss)
    for tree in [truth, iq, *trees.values()]:
        assert sorted(x.name for x in tree.get_terminals())==sorted(rows)
        assert len(splits(tree))==n-3
    assert splits(trees['old'])==splits(trees['new'])
    assert result['new_lnL']>=result['old_lnL']-1e-6
    result['scipy_abs'] = abs(float(rescore(trees['new'], rows, stats['model'], stats, ''))-result['new_lnL'])
    assert result['scipy_abs'] < .001
    for field, tag in [('lnL','Log-likelihood of the tree'), ('gamma','Gamma shape alpha'),
                       ('pinv','Proportion of invariable sites')]:
        result['iq_'+field] = float(re.search(tag+r': (\S+)', report)[1])
    result['rf_phy_truth'] = len(splits(trees['new']) ^ splits(truth))
    result['rf_iq_truth'] = len(splits(iq) ^ splits(truth))
    result['rf_phy_iq'] = len(splits(iq) ^ splits(trees['new']))
    return result


if __name__ == '__main__':
    cases = [('.', 200), ('.', 350), ('.', 500), ('.', 12), ('long', 200)]
    for i, (folder, size) in enumerate(cases):
        row = verify(Path(sys.argv[1])/folder, size, sys.argv[2] if len(sys.argv)>2 else 'release')
        if not i:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator='\n')
            writer.writeheader()
        writer.writerow(row)

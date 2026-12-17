"""Compare exported Linux/Windows PhyRust trees and independent IQ-TREE estimates."""
import csv
from copy import deepcopy
import hashlib
import math
from pathlib import Path
import re
import sys

from Bio import Phylo, SeqIO
from Bio.Data.IUPACData import ambiguous_dna_values
import numpy as np

from validate_extended import PANEL
from validate_phyrust import rescore, splits


def read_fit(path):
    prefix = str(path) + '.phyrust.'
    stats = dict(line.split('=', 1) for line in Path(prefix+'stats').read_text().splitlines() if '=' in line)
    if stats['model'] != 'JC69':
        raise ValueError(path)
    return stats, Phylo.read(prefix+'treefile', 'newick')


def iq_score(path, mode):
    report = Path(f'{path}.{mode}.iqtree').read_text()
    if 'Model of substitution: JC\n' not in report:
        raise ValueError(path)
    return float(re.search(r'Log-likelihood of the tree: ([-.0-9]+)', report)[1])


def resolved(tree):
    copy = deepcopy(tree)
    copy.collapse_all(lambda node: node.branch_length is not None and node.branch_length <= 1e-6)
    return splits(copy)


def compare(path, windows):
    rows = {r.id: np.frombuffer(bytes(r.seq), dtype='uint8') for r in SeqIO.parse(path, 'fasta')}
    stats, tree = read_fit(path)
    spr, second = read_fit(path.parent/'spr'/path.name)
    iq = Phylo.read(str(path)+'.search.treefile', 'newick')
    states = np.zeros((256, 4))
    for char, symbols in {**ambiguous_dna_values, '?': 'ACGT', '-': 'ACGT'}.items():
        states[ord(char)] = [base in symbols for base in 'ACGT']
    for candidate in (tree, second, iq):
        if sorted(t.name for t in candidate.get_terminals()) != sorted(rows):
            raise ValueError('leaf mismatch')
    ln = float(stats['lnL'])
    err = abs(ln - rescore(rows, tree, stats, states))
    fixed = abs(ln - iq_score(path, 'fixed'))
    if not (err < 1e-4 and fixed < 1e-4):
        raise ValueError((path, err, fixed))
    rf = len(splits(tree) ^ splits(iq))
    result = dict(name=path.stem, taxa=len(rows), sites=len(next(iter(rows.values()))),
                  linux=ln, iq=iq_score(path,'search'), rf=rf, normalized_rf=rf/(2*len(rows)-6),
                  collapsed_rf=len(resolved(tree) ^ resolved(iq)), spr=float(spr['lnL']), spr_rf=len(splits(second) ^ splits(iq)),
                  fixed_abs=fixed, scipy_abs=err, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    if windows:
        copy = windows/path.name
        win, wt = read_fit(copy)
        result.update(windows=float(win['lnL']), windows_rf=len(splits(tree) ^ splits(wt)))
        if (copy.read_bytes() != path.read_bytes() or result['windows_rf'] or
                sorted(t.name for t in wt.get_terminals()) != sorted(rows) or
                not math.isclose(ln, result['windows'], rel_tol=0, abs_tol=1e-6)):
            raise ValueError(result)
    return result


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    other = Path(sys.argv[2]) if len(sys.argv) > 2 else None
    results = [compare(folder/Path(line.split()[1]).with_suffix('.fa'), other)
               for line in PANEL.read_text().splitlines()]
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator='\n')
    writer.writeheader()
    writer.writerows(results)

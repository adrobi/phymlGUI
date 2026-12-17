"""Compare PhyRust trees with archived SPR and independent IQ-TREE JC searches."""
import csv
from pathlib import Path
import re
import sys

import numpy as np
from Bio import Phylo, SeqIO
from Bio.Data.IUPACData import ambiguous_dna_values

from check_extended import read_fit, resolved
from validate_phyrust import rescore, splits


def compare(path, original, extended, baseline=None):
    first = path.stem in ('woodmouse', 'yeast')
    previous = original/('jc-'+path.name) if first else extended/'spr'/path.name
    if baseline is not None:
        previous = baseline/path.name
    prefix = original/('iq-'+path.stem) if first else extended/(path.name+'.search')
    ref = Phylo.read(str(prefix)+'.treefile', 'newick')
    iq = float(re.search('Log-likelihood of the tree: ([-.0-9]+)', Path(str(prefix)+'.iqtree').read_text())[1])
    if previous.read_bytes() != path.read_bytes():
        raise ValueError(f'FASTA changed: {path}')
    old, before = read_fit(previous)
    new, after = read_fit(path)
    rows = {r.id: np.frombuffer(bytes(r.seq), dtype='uint8') for r in SeqIO.parse(path, 'fasta')}
    for tree in (ref, before, after):
        if sorted(t.name for t in tree.get_terminals()) != sorted(rows):
            raise ValueError('leaf mismatch')
    states = np.zeros((256, 4))
    for char, symbols in {**ambiguous_dna_values, '?': 'ACGT', '-': 'ACGT'}.items():
        states[ord(char)] = [base in symbols for base in 'ACGT']
    error = abs(float(new['lnL']) - rescore(rows, after, new, states))
    if not error < 1e-4 or any(s['starts'] != '2' or s['search'] != 'SPR' for s in (old, new)):
        raise ValueError(path)
    return dict(name=path.stem, previous=old['lnL'], current=new['lnL'], iq=iq,
                previous_rf=len(splits(before) ^ splits(ref)), current_rf=len(splits(after) ^ splits(ref)),
                collapsed_rf=len(resolved(after) ^ resolved(ref)), scipy_abs=error)


if __name__ == '__main__':
    folder, original, extended, *baseline = map(Path, sys.argv[1:])
    data = [compare(p, original, extended, *baseline) for p in sorted(folder.glob('*.fa'))]
    if len(data) != 7:
        raise ValueError('expected seven alignments')
    out = csv.DictWriter(sys.stdout, fieldnames=data[0], lineterminator='\n')
    out.writeheader()
    out.writerows(data)

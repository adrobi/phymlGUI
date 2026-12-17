"""Re-run the new empirical-frequency models and check exported rates and likelihoods."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
from Bio import Phylo, SeqIO
from Bio.Data.IUPACData import ambiguous_dna_values

from validate_phyrust import rescore


def check(source, work, name):
    fasta = work/(name+'.fa')
    shutil.copyfile(source, fasta)
    exe = Path(__file__).resolve().parents[1]/'bin/phyrust'
    subprocess.run([exe, fasta, '--model', name, '--threads', '4'], check=True, stdout=subprocess.DEVNULL)
    rows = {r.id: np.frombuffer(bytes(r.seq), dtype='uint8') for r in SeqIO.parse(fasta, 'fasta')}
    prefix = str(fasta)+'.phyrust.'
    tree = Phylo.read(prefix+'treefile', 'newick')
    lines = Path(prefix+'stats').read_text().splitlines()
    stats = dict(line.split('=', 1) for line in lines if '=' in line)
    if stats['model'] != name:
        raise ValueError(stats['model'])
    states = np.zeros((256, 4))
    for code, symbols in {**ambiguous_dna_values, '?': 'ACGT', '-': 'ACGT'}.items():
        states[ord(code)] = [base in symbols for base in 'ACGT']
    values = np.concatenate(list(rows.values()))
    counts = np.maximum(1e-6, [np.count_nonzero(values == c) for c in b'ACGT'])
    np.testing.assert_allclose(json.loads(stats['frequencies']), counts/counts.sum(), atol=1e-12)
    rates = json.loads(stats['rates'])
    indices = range(6) if name.startswith('F81') else (0, 2, 3, 5)
    if any(rates[i] != 1 for i in indices) or sorted(rows) != sorted(t.name for t in tree.get_terminals()):
        raise ValueError(name)
    score = rescore(rows, tree, stats, states)
    error = abs(float(stats['lnL'])-score)
    if not error < 1e-4:
        raise ValueError(error)
    return dict(model=name, lnL=stats['lnL'], scipy_abs=error, AG=rates[1], CT=rates[4])


if __name__ == '__main__':
    source, work = map(Path, sys.argv[1:])
    work.mkdir(parents=True, exist_ok=True)
    results = [check(source, work, base+suffix) for base in ('F81', 'TN93')
               for suffix in ('', '+I', '+G4', '+I+G4')]
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator='\n')
    writer.writeheader()
    writer.writerows(results)

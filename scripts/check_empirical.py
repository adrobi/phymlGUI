"""Rescore the fitted models on both full alignments, including ambiguous bases."""
import csv
import json
from pathlib import Path
import sys

from Bio import Phylo, SeqIO
from Bio.Data.IUPACData import ambiguous_dna_values
import numpy as np
from validate_phyrust import rescore
from validate_empirical import SOURCES


def verify(folder, names=SOURCES):
    states = np.zeros((256, 4))
    for code, symbols in {**ambiguous_dna_values, '?': 'ACGT', '-': 'ACGT'}.items():
        states[ord(code)] = [base in symbols for base in 'ACGT']
    for name in names:
        path = folder / (name+'.fa')
        rows = {r.id: np.frombuffer(bytes(r.seq), dtype='uint8') for r in SeqIO.parse(path,'fasta')}
        prefix = str(path)+'.phyrust.'
        lines = Path(prefix+'stats').read_text().splitlines()
        stats = dict(line.split('=',1) for line in lines if '=' in line)
        tree = Phylo.read(prefix+'treefile','newick')
        assert sorted(rows) == sorted(t.name for t in tree.get_terminals())
        score = rescore(rows, tree, stats, states)
        error = abs(score - float(stats['lnL']))
        fits = [line.split('=',1)[1].split('\t') for line in lines if line.startswith('candidate=')]
        assert len(fits) in (16, 24) and len({f[0] for f in fits}) == len(fits)
        winners = [min(fits, key=lambda x: float(x[i]))[0] for i in [3,4,5]]
        assert winners[-1] == stats['model']
        assert abs(max(json.loads(stats['start_lnL'])) - score) < 1e-4
        with open(prefix+'signals.tsv') as stream:
            signals = list(csv.DictReader(stream,delimiter='\t'))
        assert len(signals) == len(rows)-3
        print(name, winners, score, error)
        assert error < 1e-4


if __name__ == '__main__':
    verify(Path(sys.argv[1]), sys.argv[2:] or SOURCES)

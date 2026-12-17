"""Verify trees with an independent, uncompressed likelihood calculation."""
import csv
import hashlib
from pathlib import Path
import sys

from Bio import Phylo, SeqIO
import numpy as np
from check_memory_panel import read_fit
from check_scale import splits
from panel7 import AA, rescore
from vector_panel import cases


def stats(path):
    return dict(line.split('=', 1) for line in path.read_text().splitlines() if '=' in line)


def check(folder, model, series, seed):
    fasta = folder/'input.fa'
    rows = {r.id: np.frombuffer(bytes(r.seq), dtype='uint8') for r in SeqIO.parse(fasta, 'fasta')}
    labels = {key: i for i, key in enumerate(rows)}
    tips = np.zeros((256, 20))
    for i, aa in enumerate(AA):
        tips[ord(aa), i] = 1
    for char in '-X?':
        tips[ord(char)] = 1
    assert all(tips[row].any(axis=1).all() for row in rows.values())
    truth = None if series == 'real' else splits(Phylo.read(folder/'truth.nwk', 'newick'), labels)
    sweep = series == 'long'
    fit = stats(folder/('sweep.stats' if sweep else 'new/in.fa.phyrust.stats'))
    assert fit['model'] == model+'+G4'
    reference = None
    engines = ['new'] if series == 'full' else ['new', 'old', 'iq', 'rax']
    for engine in (['sweep'] if sweep else engines):
        out = folder/engine
        if sweep:
            file, score, alpha = folder/'sweep.nwk', fit['lnL'], fit['gamma']
            cost = folder/'sweep.cost'
        else:
            assert (out/'in.fa').read_bytes() == fasta.read_bytes()
            file, score, alpha = read_fit(out, engine)
            cost = out/'cost'
        t = Phylo.read(file, 'newick')
        parts = splits(t, labels)
        if reference is None:
            reference = parts, file.read_bytes(), score, alpha
        if engine == 'old':
            assert reference[1:] == (file.read_bytes(), score, alpha), folder
        value = rescore(t, rows, model+'+G4', dict(fit, gamma=alpha), '', tips)
        err = abs(float(score)-value)
        if not err < (0.1 if engine in ['iq','rax'] else .001):
            raise ValueError((folder, engine, value, score, err))
        seconds, rss = cost.read_text().split()
        yield dict(dataset=folder.name, seed=seed if series != 'real' else '', model=fit['model'],
                   taxa=len(rows), sites=len(next(iter(rows.values()))), engine=engine,
                   seconds=seconds, peak_KiB=rss, lnL=score, alpha=alpha, abs_error=err,
                   RF_truth=len(parts ^ truth) if truth is not None else '',
                   RF_new=len(parts ^ reference[0]) if not sweep else '',
                   sweep_s=fit.get('seconds',''), stride=fit.get('stride',''), nni=fit.get('nni',''),
                   sha256=hashlib.sha256(fasta.read_bytes()).hexdigest())


if __name__ == '__main__':
    dest, group = sys.argv[1:]
    writer = None
    for key, m, _, _, rep in cases('long' if group == 'full' else group):
        for result in check(Path(dest)/key, m, group, rep):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=result, lineterminator='\n')
                writer.writeheader()
            writer.writerow(result)

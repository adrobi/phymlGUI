"""Recompute scores from saved trees and verify paired gap masks."""
import csv
import hashlib
from pathlib import Path
import sys
import numpy as np
from Bio import Phylo, SeqIO
from check_memory_panel import read_fit
from check_scale import splits
from newton_panel import cases
from panel7 import AA, rescore


def alignment(folder):
    return {r.id: np.frombuffer(bytes(r.seq), dtype='uint8')
            for r in SeqIO.parse(folder/'input.fa','fasta')}


def check(folder, model, scenario, engines, *, all_spr=False):
    rows = alignment(folder)
    labels = {key:i for i,key in enumerate(rows)}
    sites = len(next(iter(rows.values())))
    truth = None
    if (folder/'truth.nwk').exists():
        truth = splits(Phylo.read(folder/'truth.nwk','newick'),labels)
        other = folder if scenario=='scale' else folder.with_name(folder.name.rsplit('-',1)[0]+'-complete')
        assert (folder/'truth.nwk').read_bytes() == (other/'truth.nwk').read_bytes()
        original = alignment(other)
        for key,row in rows.items():
            present = row != ord('-')
            assert np.array_equal(row[present],original[key][present])
            assert (~present).sum() == (0 if scenario in ('complete','scale') else sites//4)
    tips = np.zeros((256,20))
    for i,aa in enumerate(AA):
        tips[ord(aa),i] = 1
    for char in 'X-?':
        tips[ord(char)] = 1
    assert all(tips[row].any(axis=1).all() for row in rows.values())
    stats = dict(x.split('=',1) for x in
                 (folder/('old-spr' if all_spr else 'old')/'in.fa.phyrust.stats').read_text().splitlines())
    assert stats['model']==model+'+G4'
    raw = (folder/'input.fa').read_bytes()
    reference = None
    for engine in engines:
        if not all_spr and engine.endswith('-spr') and scenario not in ['fn3','Pkinase']:
            continue
        path = folder/engine
        if engine not in ['iq','rax']:
            expected = 'SPR' if engine.endswith('-spr') else 'NNI'
            assert 'search='+expected in (path/'in.fa.phyrust.stats').read_text().splitlines()
        assert (path/'in.fa').read_bytes()==raw
        file, score, alpha = read_fit(path,engine)
        tree = Phylo.read(file,'newick')
        parts = splits(tree,labels)
        value = rescore(tree,rows,model+'+G4',dict(stats,gamma=alpha),'',tips)
        error = abs(float(score)-value)
        if not error < (0.1 if engine in ['iq','rax'] else .001):
            raise ValueError((folder,engine,error))
        wall,rss = (path/'cost').read_text().split()
        if reference is None:
            reference = parts
        yield dict(dataset=folder.name,scenario=scenario,model=stats['model'],taxa=len(rows),
                   sites=sites,engine=engine,lnL=score,alpha=alpha,abs_error=error,
                   RF_truth=len(parts^truth) if truth is not None else '',
                   RF_old=len(parts^reference),seconds=wall,peak_KiB=rss,
                   sha256=hashlib.sha256(raw).hexdigest())


if __name__ == '__main__':
    dest,group,*programs = sys.argv[1:]
    writer = None
    for item in cases(Path(dest),group):
        for result in check(*item, ['old',*programs]):
            if writer is None:
                writer = csv.DictWriter(sys.stdout,fieldnames=result,lineterminator='\n')
                writer.writeheader()
            writer.writerow(result)

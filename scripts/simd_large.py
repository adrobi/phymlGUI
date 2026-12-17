"""Recheck large searches and summarize repeated sweep timings."""
import csv
from pathlib import Path
import sys
import hashlib
from Bio import Phylo, SeqIO
import numpy as np
from check_scale import splits
from panel7 import AA, rescore


def stats(path):
    return dict(line.split('=',1) for line in path.read_text().splitlines())


def large(root, baseline):
    for n in (1000,2500,5000):
        src = baseline/str(n)
        previous = src/'new'
        current = root/str(n)/'new'
        raw = (src/'input.fa').read_bytes()
        rows = {r.id: np.array([AA.index(c) for c in str(r.seq)])
                for r in SeqIO.parse(src/'input.fa','fasta')}
        labels = {key:i for i,key in enumerate(rows)}
        truth = splits(Phylo.read(src/'truth.nwk','newick'),labels)
        for tag,out in [('before',previous),('after',current)]:
            if (out/'in.fa').read_bytes()!=raw:
                raise ValueError(out)
            meta = stats(out/'in.fa.phyrust.stats')
            if (meta['model'],meta['search'],meta['starts'])!=('LG+G4','SPR','1'):
                raise ValueError(meta)
            path = out/'in.fa.phyrust.treefile'
            tree = Phylo.read(path,'newick')
            topology = splits(tree,labels)
            value = rescore(tree,rows,meta['model'],meta,'')
            error = abs(float(meta['lnL'])-value)
            if not error<1e-5:
                raise ValueError((out,error))
            seconds,peak = (out/'cost').read_text().split()[:2]
            if tag == 'before':
                reference = topology
            yield dict(taxa=n,mode=tag,seconds=seconds,peak_KiB=peak,lnL=meta['lnL'],
                       RF_truth=len(topology^truth),abs_error=error,RF_old=len(reference^topology),
                       same_tree=path.read_bytes()==(previous/path.name).read_bytes(),
                       sha256=hashlib.sha256(raw).hexdigest())


def sweeps(root,baseline):
    for n in (1000,2500,5000):
        first = root/f'sweep-{n}-old-1'
        labels = {row.id: i for i, row in enumerate(
            SeqIO.parse(first/'input.fa', 'fasta'))}
        reference = splits(Phylo.read(first/'sweep.nwk', 'newick'), labels)
        for rep in (1,2,3):
            for mode in ('old','portable','new'):
                folder = root/f'sweep-{n}-{mode}-{rep}'
                if (folder/'input.fa').read_bytes()!=(baseline/str(n)/'input.fa').read_bytes():
                    raise ValueError(folder)
                params = stats(folder/'sweep.stats')
                tree = Phylo.read(folder/'sweep.nwk', 'newick')
                distance = len(reference ^ splits(tree, labels))
                yield dict(taxa=n,repeat=rep,mode=mode,seconds=params['seconds'],
                           lnL=params['lnL'],nni=params['nni'],
                           RF_old=distance, same_tree=(first/'sweep.nwk').read_bytes()==(folder/'sweep.nwk').read_bytes())


if __name__=='__main__':
    dest,base,mode = sys.argv[1:]
    rows=list({'large':large,'sweeps':sweeps}[mode](Path(dest),Path(base)))
    writer=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)

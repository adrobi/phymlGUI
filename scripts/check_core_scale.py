"""Generate and validate the large-tree comparison for core_panel."""
from pathlib import Path
import csv
import hashlib
import sys
import numpy as np
from Bio import Phylo, SeqIO
from memory_panel import generate
from check_memory_panel import read_fit
from check_scale import splits
from panel7 import AA, rescore

SIZES = (1000,2500,5000)


def verify(folder, n):
    raw = (folder/'input.fa').read_bytes()
    rows = {r.id: np.array([AA.index(c) for c in str(r.seq)])
            for r in SeqIO.parse(folder/'input.fa','fasta')}
    labels = {key:i for i,key in enumerate(rows)}
    if len(labels)!=n or any(len(row)!=64 for row in rows.values()):
        raise ValueError(folder)
    truth = splits(Phylo.read(folder/'truth.nwk','newick'),labels)
    previous = None
    for engine in ('old','new'):
        out = folder/engine
        if (out/'in.fa').read_bytes()!=raw or int((out/'status').read_text())!=0:
            raise ValueError(out)
        stats = dict(x.split('=',1) for x in (out/'in.fa.phyrust.stats').read_text().splitlines())
        if (stats['model'],stats['search'],stats['starts'])!=('LG+G4','SPR','1'):
            raise ValueError(out)
        file, score, alpha = read_fit(out,engine)
        tree = Phylo.read(file,'newick')
        topology = splits(tree,labels)
        value = rescore(tree,rows,'LG+G4',stats,'')
        if not abs(value-float(score)) < 1e-5:
            raise ValueError((out,score,value))
        if previous is None:
            previous = (topology,value)
        if value < previous[1]-1e-6:
            raise ValueError((out,'likelihood loss'))
        seconds, rss, user, system = (out/'cost').read_text().split()
        yield dict(taxa=n,sites=64,engine=engine,lnL=score,alpha=alpha,
                   abs_error=abs(value-float(score)),delta=value-previous[1],
                   RF_truth=len(topology^truth),RF_old=len(topology^previous[0]),
                   seconds=seconds,peak_KiB=rss,user_s=user,system_s=system,
                   sha256=hashlib.sha256(raw).hexdigest())


if __name__ == '__main__':
    dest,mode = sys.argv[1:]
    root = Path(dest)
    if mode=='prepare':
        for n in SIZES:
            generate(root/str(n),'LG',n,64,940000+n)
    elif mode=='check':
        rows = [r for n in SIZES for r in verify(root/str(n),n)]
        writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

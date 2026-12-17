"""Audit the common-start panel and independently rescore every saved fit."""
import ast
import csv
import hashlib
from pathlib import Path
import sys

from Bio import Phylo, SeqIO
import numpy as np

from budget_panel import LIMIT, SIZES
from check_memory_panel import read_fit
from check_scale import splits
from panel7 import AA, rescore


def stats(out):
    return dict(line.split('=',1) for line in (out/'in.fa.phyrust.stats').read_text().splitlines()
                if not line.startswith('time='))


def costs(out):
    code = int((out/'status').read_text())
    if code not in (0,124):
        raise ValueError(f'{out}: exit {code}')
    sec, rss, user, system = map(float,(out/'cost').read_text().splitlines()[-1].split())
    return code, sec, int(rss), user+system


def verify(folder, base):
    n = int(folder.name)
    model = base+'+G4'
    raw = (folder/'input.fa').read_bytes()
    rows = {r.id: np.array([AA.index(c) for c in str(r.seq)])
            for r in SeqIO.parse(folder/'input.fa','fasta')}
    labels = {key:i for i,key in enumerate(rows)}
    if len(rows)!=n or any(len(row)!=96 for row in rows.values()):
        raise ValueError(folder)

    def signature(path):
        return splits(Phylo.read(path,'newick'),labels)

    truth = signature(folder/'truth.nwk')
    starts = [signature(folder/f'start{i}.nwk') for i in range(3)]
    if len(set(map(frozenset,starts)))!=3:
        raise ValueError('duplicate start')
    ref = stats(folder/'new')
    if ref!=stats(folder/'old') or ref['model']!=model or ref['search']!='SPR':
        raise ValueError(f'{folder}: fit changed')
    if (folder/'new/in.fa.phyrust.treefile').read_bytes()!=(folder/'old/in.fa.phyrust.treefile').read_bytes():
        raise ValueError(f'{folder}: tree changed')
    scores = ast.literal_eval(ref['start_lnL'])
    if len(scores)!=3 or abs(max(scores)-float(ref['lnL']))>1e-6:
        raise ValueError('missing or inconsistent start results')
    for engine in ('old','new','iq','rax'):
        external = engine in ('iq','rax')
        elapsed = cpu = peak = 0
        values = []
        for i in range(3 if external else 1):
            out = folder/engine/str(i) if external else folder/engine
            code, sec, rss, used = costs(out)
            elapsed += sec
            cpu += used
            peak = max(peak,rss)
            if code:
                break
            if (out/'in.fa').read_bytes()!=raw:
                raise ValueError(out)
            if engine=='iq' and f'Reading input tree file {folder}/start{i}.nwk' not in (out/'stdout').read_text():
                raise ValueError(out)
            if engine=='rax' and signature(out/'result.raxml.startTree')!=starts[i]:
                raise ValueError(out)
            file, reported, alpha = read_fit(out,engine)
            tree = Phylo.read(file,'newick')
            rf = len(splits(tree,labels)^truth)
            value = rescore(tree,rows,model,dict(ref,gamma=alpha),'')
            error = abs(float(reported)-value)
            if not error < (0.1 if external else 1e-5):
                raise ValueError((out,reported,value,error))
            values.append((float(reported),value,rf,error))
        best = max(values,key=lambda v:v[0]) if values else None
        if not code and (elapsed>LIMIT+0.1 or cpu>4*LIMIT+0.1):
            raise ValueError('budget exceeded')
        yield dict(model=model,taxa=n,sites=96,engine=engine,status=code,
                   seconds=round(elapsed,2),cpu_s=round(cpu,2),peak_KiB=peak,
                   lnL=best[0] if best else '',rescored=best[1] if best else '',
                   RF=best[2] if best else '',nRF=best[2]/(2*n-6) if best else '',
                   max_error=max((v[3] for v in values),default=''),
                   start_lnL=[v[0] for v in values] if external else scores,
                   sha256=hashlib.sha256(raw).hexdigest())


if __name__ == '__main__':
    dest, base = sys.argv[1:]
    rows = [r for n in reversed(SIZES) for r in verify(Path(dest).resolve()/str(n),base)]
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)

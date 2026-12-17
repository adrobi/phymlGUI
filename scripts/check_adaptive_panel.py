"""Verify all paired adaptive SPR results, including the exported likelihoods."""
import csv
import hashlib
from pathlib import Path
import re
import sys
import numpy as np
from Bio import Phylo, SeqIO
from adaptive_panel import CASES, LONG, STRESS
from panel7 import AA, rescore, splits
from validate_performance import read_fit
from validate_phyrust import rescore as dna_score


def check(d,key):
    n,m,seed,model=CASES[key]
    folder=d/'inputs'/key
    data=(folder/'input.fa').read_bytes()
    alphabet='ACGT' if model=='JC69' else AA
    rows={r.id: np.array([alphabet.index(c) for c in str(r.seq)])
          for r in SeqIO.parse(folder/'input.fa','fasta')}
    assert len(rows)==n and all(len(seq)==m for seq in rows.values())
    def topology(tree):
        assert sorted(x.name for x in tree.get_terminals())==sorted(rows)
        assert all(np.isfinite(x.branch_length) and x.branch_length>0
                   for x in tree.find_clades() if x!=tree.root)
        edges=splits(tree)
        assert len(edges)==n-3
        return edges
    truth=topology(Phylo.read(folder/'truth.nwk','newick'))
    result=dict(key=key,series='long' if key in LONG else 'stress' if key in STRESS else 'primary',
                taxa=n,sites=m,seed=seed,model=model,sha256=hashlib.sha256(data).hexdigest())
    trees={}
    for mode in ('old','new'):
        out=d/mode/key
        assert data==(out/'input.fa').read_bytes()
        stats,tree=read_fit(out,'input')
        assert stats['model']==model and stats['search']=='SPR' and stats['starts']=='1'
        trees[mode]=topology(tree)
        score=float(stats['lnL'])
        ref=dna_score(rows,tree,stats) if model=='JC69' else rescore(tree,rows,model,stats,'')
        err=abs(float(ref)-score)
        assert err<.001, (key,mode,err)
        wall,rss=(out/'cost').read_text().split()
        result.update({mode+'_lnL':score,mode+'_rf':len(trees[mode]^truth),
                       mode+'_s':float(wall),mode+'_KiB':int(rss),mode+'_error':err})
    result['gain']=round(result['new_lnL']-result['old_lnL'],8)
    assert result['gain']>=-1e-6
    result['rf_between']=len(trees['old']^trees['new'])
    result['iq_lnL']=result['iq_rf']=''
    if key in LONG:
        iq=d/'iq'/key
        assert data==(iq/'input.fa').read_bytes()
        report=(iq/'iq.iqtree').read_text()
        assert re.search(r'Model of substitution: (\S+)',report)[1]==('JC' if model=='JC69' else model)
        result['iq_lnL']=float(re.search(r'Log-likelihood of the tree: (\S+)',report)[1])
        result['iq_rf']=len(topology(Phylo.read(iq/'iq.treefile','newick'))^truth)
    return result


if __name__=='__main__':
    for i,case in enumerate(sys.argv[2:] or CASES):
        row=check(Path(sys.argv[1]),case)
        if not i:
            writer=csv.DictWriter(sys.stdout,fieldnames=row,lineterminator='\n')
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()

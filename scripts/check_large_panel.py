"""Check likelihoods, taxa, topology and time for each large-panel pair."""
import csv
import hashlib
from pathlib import Path
import re
import sys
import numpy as np
from Bio import Phylo, SeqIO
from Bio.Data.IUPACData import ambiguous_dna_values
from large_panel import REAL, SIM
from panel7 import AA, rescore, splits
from validate_performance import read_fit
from validate_phyrust import rescore as dna_score


def check(d, name):
    fasta=d/(name+'.fa')
    rows={r.id: np.frombuffer(bytes(r.seq), dtype='uint8') for r in SeqIO.parse(fasta,'fasta')}
    model='JC69' if name=='carnivores' else 'LG+G4' if name in REAL else 'POISSON+I+G4'
    result=dict(name=name, model=model, taxa=len(rows), sites=len(next(iter(rows.values()))),
                sha256=hashlib.sha256(fasta.read_bytes()).hexdigest())
    partitions={}
    for mode in ('old','new','iq','truth'):
        if mode=='truth':
            if name not in SIM:
                continue
            tree=Phylo.read(d/(name+'.nwk'),'newick')
        elif mode=='iq':
            report=(d/mode/(name+'.iqtree')).read_text()
            assert re.search(r'Model of substitution: (\S+)',report)[1]==('JC' if model=='JC69' else model)
            result['iq_lnL']=float(re.search(r'Log-likelihood of the tree: (\S+)',report)[1])
            tree=Phylo.read(d/mode/(name+'.treefile'),'newick')
        else:
            assert (d/mode/fasta.name).read_bytes()==fasta.read_bytes()
            stats,tree=read_fit(d/mode,name)
            assert stats['model']==model and stats['search']=='NNI' and stats['starts']=='1'
            result[mode+'_lnL']=float(stats['lnL'])
            wall,rss=(d/mode/(name+'.cost')).read_text().split()
            result[mode+'_s']=float(wall)
            result[mode+'_KiB']=int(rss)
            if mode=='new':
                if model=='JC69':
                    tips=np.zeros((256,4))
                    for char,values in {**ambiguous_dna_values,'-':'ACGT','?':'ACGT'}.items():
                        tips[ord(char)]=[c in values for c in 'ACGT']
                    score=dna_score(rows,tree,stats,tips)
                else:
                    tips=np.zeros((256,20))
                    for i,c in enumerate(AA):
                        tips[ord(c),i]=1
                    for c in '-X?':
                        tips[ord(c)]=1
                    assert all(tips[r].any(axis=1).all() for r in rows.values())
                    score=rescore(tree,rows,model,stats,'',tips)
                result['scipy_abs']=abs(float(score)-result['new_lnL'])
                assert result['scipy_abs']<.001, result
        assert sorted(x.name for x in tree.get_terminals())==sorted(rows)
        partitions[mode]=splits(tree)
        assert len(partitions[mode])==len(rows)-3, (name,mode,len(partitions[mode]))
    result['gain']=round(result['new_lnL']-result['old_lnL'],7)
    assert result['gain']>=-1e-6
    for a,b in [('old','new'),('old','iq'),('new','iq'),('old','truth'),('new','truth'),('iq','truth')]:
        result['rf_'+a+'_'+b]=len(partitions[a]^partitions[b]) if b in partitions else ''
    return result


if __name__=='__main__':
    for i,key in enumerate(sys.argv[2:] or REAL+['carnivores']+SIM):
        row=check(Path(sys.argv[1]),key)
        if not i:
            writer=csv.DictWriter(sys.stdout,fieldnames=row,lineterminator='\n')
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()

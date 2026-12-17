"""Verify unrooted splits using bit sets and independent Poisson pruning."""
import csv
import hashlib
from pathlib import Path
import re
import sys
import numpy as np
from Bio import Phylo, SeqIO
from scipy.special import logsumexp
from panel7 import AA, classes
from scale_panel import CASES


def splits(t,labels):
    assert sorted(x.name for x in t.get_terminals())==sorted(labels)
    result=set()
    n=len(labels)
    mask=(1<<n)-1

    def visit(node):
        if node!=t.root:
            assert np.isfinite(node.branch_length) and node.branch_length>=0
        if node.is_terminal():
            return 1<<labels[node.name]
        part=0
        for child in node.clades:
            part |= visit(child)
        if 1<part.bit_count()<n-1:
            result.add(part if part&1 else mask^part)
        return part

    assert visit(t.root)==mask and len(result)==n-3
    return result


def poisson(tree,rows,alpha):
    # Equal-rates transition matrix: exp(-20t/19) I plus a uniform component.
    # Integrate rate classes in log space, without column compression.
    eye=np.eye(20)
    def visit(node,r):
        if node.is_terminal():
            return eye[rows[node.name]],0.
        x,offset=1.,0.
        for child in node.clades:
            y,scale=visit(child,r)
            q=np.exp(-20./19*child.branch_length*r)
            x=x*(q*y+(1.-q)*y.mean(axis=1,keepdims=True))
            offset=offset+scale
        normalizer=x.max(axis=1)
        assert np.all(normalizer>0)
        return x/normalizer[:,None],offset+np.log(normalizer)
    terms=[]
    for r,w in classes(alpha,0):
        x,scale=visit(tree.root,r)
        terms.append(np.log(x.mean(axis=1))+scale+np.log(w))
    return float(logsumexp(terms,axis=0).sum())


def check(d,key):
    n,m=CASES[key]
    fa=d/'inputs'/(key+'.fa')
    rows={r.id:np.array([AA.index(c) for c in str(r.seq)],dtype=np.uint8)
          for r in SeqIO.parse(fa,'fasta')}
    labels={label:i for i,label in enumerate(rows)}
    assert len(rows)==n and all(len(row)==m for row in rows.values())
    truth=splits(Phylo.read(fa.with_suffix('.nwk'),'newick'),labels)
    result=dict(name=key,taxa=n,sites=m,sha256=hashlib.sha256(fa.read_bytes()).hexdigest())
    partitions={}
    for mode in ('new','old','nj','oldnj','iq'):
        folder=d/mode
        cost=folder/(key+'.cost')
        stem=folder/(key+'.fa')
        fields=cost.read_text().split() if cost.exists() else []
        if not fields or fields[-1]=='124':
            assert mode!='new'
            continue
        assert stem.read_bytes()==fa.read_bytes()
        result[mode+'_s'],result[mode+'_KiB']=fields
        if mode.endswith('nj'):
            path=folder/(key+'.log')
        elif mode=='iq':
            path=folder/(key+'.treefile')
            report=(folder/(key+'.iqtree')).read_text()
            assert 'Model of substitution: POISSON\n' in report
            result['iq_lnL']=float(re.search(r'Log-likelihood of the tree: (\S+)',report)[1])
        else:
            path=Path(str(stem)+'.phyrust.treefile')
            stats=dict(x.split('=',1) for x in Path(str(stem)+'.phyrust.stats').read_text().splitlines() if '=' in x)
            assert stats['model']==('POISSON+G4' if key=='gamma' else 'POISSON')
            assert stats['starts']=='1' and stats['search']=='NNI'
            result[mode+'_lnL']=float(stats['lnL'])
        tree=Phylo.read(path,'newick')
        partitions[mode]=splits(tree,labels)
        result[mode+'_rf']=len(partitions[mode]^truth)
        if mode=='new':
            diff=abs(poisson(tree,rows,float(stats.get('gamma',0)))-result['new_lnL'])
            assert diff<.001,(key,diff)
            result['residual']=diff
            with open(str(stem)+'.phyrust.signals.tsv') as stream:
                assert sum(1 for _ in stream)==n-2
    for a,b in [('new','old'),('nj','oldnj'),('new','iq')]:
        if a in partitions and b in partitions:
            result[a+'_'+b+'_rf']=len(partitions[a]^partitions[b])
    return result


if __name__=='__main__':
    data=[check(Path(sys.argv[1]),k) for k in sys.argv[2:] or CASES]
    writer=csv.DictWriter(sys.stdout,fieldnames=list(dict.fromkeys(k for r in data for k in r)),lineterminator='\n')
    writer.writeheader()
    writer.writerows(data)

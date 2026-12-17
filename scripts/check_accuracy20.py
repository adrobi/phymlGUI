"""Audit holdout results, mixture probabilities and ensemble medoids."""
import ast
import csv
import hashlib
from pathlib import Path
import sys
import numpy as np
from Bio import Phylo
from scipy.linalg import expm
from panel7 import ROOT, AA, classes
from check_scale import splits
from check_newton_panel import alignment

WORK = ROOT/'build/accuracy'
OUT = ROOT/'docs/validation/accuracy20'
PANELS = {'main': (2000, ['ext','adapt1','adapt2']), 'mix': (120,['mix']), 'extra': (48,['extra'])}


PANELS['extended']=(48,['extended'])


def mixture(tree, rows, alpha):
    tips = np.zeros((256,20))
    for j,c in enumerate(AA):
        tips[ord(c),j]=1
    tips[ord('-')]=1
    def likelihood(node, rate):
        if node.is_terminal():
            return tips[rows[node.name]]
        return np.prod([likelihood(child,rate) @ expm(q*rate*child.branch_length).T
                        for child in node.clades], axis=0)
    prob=0.
    for model in ('lg','wag'):
        data = np.fromstring((ROOT/f'phyrust/matrices/{model}.dat').read_text(),sep=' ')
        pi=data[190:]/data[190:].sum()
        q=np.zeros((20,20))
        q[np.tril_indices(20,-1)]=data[:190]
        q=(q+q.T)*pi
        np.fill_diagonal(q,-q.sum(axis=1))
        q /= -pi@q.diagonal()
        for rate, weight in classes(alpha,0):
            prob += .5*weight*(likelihood(tree.root,rate)@pi)
    return np.log(prob).sum()


def audit(row, folder, labels, truth, extended=False):
    out = folder/row['engine']
    if extended and (out/'status').read_text().split()[0] in ('-24','timeout','-9'):
        out=folder/(row['engine']+'-90')
    assert (out/'status').read_text().split()[1] == row['seconds']
    if row['status'] != '0':
        return
    if row['engine']=='phyml':
        lines=(out/'in.phy').read_text().splitlines()
        assert list(map(int,lines[0].split())) == [len(labels),int(row['sites'])]
        assert ''.join('>'+k+'\n'+v+'\n' for k,v in (l.split() for l in lines[1:]))==(folder/'input.fa').read_text()
        assert 'Number of classes: 4' in ' '.join((out/'in.phy_phyml_stats.txt').read_text().split())
        return
    assert (out/'in.fa').read_bytes()==(folder/'input.fa').read_bytes()
    if row['engine'] in ('iq','rax'):
        return
    def path(suffix):
        return out/('in.fa.phyrust.'+suffix)
    stats=dict(line.split('=',1) for line in path('stats').read_text().splitlines())
    scores=ast.literal_eval(stats['start_lnL'])
    assert abs(max(scores)-float(stats['lnL']))<1e-6
    row.update(starts=len(scores),lnL=stats['lnL'])
    if row['engine']=='base':
        return
    assert stats['guided']=='true' and 2<=len(scores)<=3
    members=[splits(t,labels) for t in Phylo.parse(path('ensemble.nwk'),'newick')]
    assert len(set(map(frozenset,members)))==len(members)==int(stats['unique_topologies'])
    assert members[0]==splits(Phylo.read(path('treefile'),'newick'),labels)
    table=list(csv.DictReader(path('ensemble.tsv').open(),delimiter='\t'))
    assert sum(int(x['starts']) for x in table)==len(scores)
    sums=[sum(len(x^y) for y in members) for x in members]
    assert sums==[int(x['RF_sum']) for x in table]
    medoid=splits(Phylo.read(path('medoid.nwk'),'newick'),labels)
    assert medoid==members[sums.index(min(sums))]
    row.update(unique=len(members),medoid_RF=len(truth^medoid))
    if row['engine']=='mix':
        tree=Phylo.read(path('treefile'),'newick')
        error=abs(mixture(tree,alignment(folder),float(stats['gamma']))-float(stats['lnL']))
        assert error<1e-6, (folder,error)
        row['abs_error']=error


def panel(name):
    n,files=PANELS[name]
    cases={}
    for file in files:
        with (WORK/(file+'.csv')).open() as stream:
            for r in csv.DictReader(stream):
                case=cases.setdefault(int(r['seed']),{})
                assert r['engine'] not in case
                case[r['engine']]=r
    assert len(cases)==n
    seen=set()
    for seed,case in sorted(cases.items()):
        assert set(case)==({'mix','LG','WAG'} if name=='mix' else {'base','adaptive','iq','rax','phyml'})
        r=next(iter(case.values()))
        folder=WORK/f"{r['model']}-{seed}-{r['mask']}"
        digest=hashlib.sha256((folder/'input.fa').read_bytes()).hexdigest()
        assert digest not in seen
        seen.add(digest)
        labels={key:i for i,key in enumerate(alignment(folder))}
        truth=splits(Phylo.read(folder/'truth.nwk','newick'),labels)
        for row in case.values():
            assert row['sha256']==digest
            audit(row,folder,labels,truth,name=="extended")
    rows=[row for case in cases.values() for row in case.values()]
    with (OUT/(name+'.csv')).open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    complete=[c for c in cases.values() if all(r['status']=='0' for r in c.values())]
    print(name,len(complete),'of',n)
    ref='mix' if name=='mix' else 'adaptive'
    a=np.array([float(c[ref]['nRF']) for c in complete])
    rng=np.random.default_rng(12871)
    indices=rng.integers(len(a),size=(5000,len(a)))
    for key in sorted(next(iter(cases.values()))):
        b=np.array([float(c[key]['nRF']) for c in complete])
        delta=a-b
        print(key,'failed',sum(c[key]['status']!='0' for c in cases.values()),
              'nRF',round(b.mean(),6),'exact',sum(b==0),'W/T/L',sum(delta<0),sum(delta==0),sum(delta>0),
              'CI',np.quantile(delta[indices].mean(axis=1),[.025,.975]),
              'seconds',np.quantile([float(c[key]['seconds']) for c in complete],[.25,.5,.75]))
    rr=[c[ref] for c in complete]
    print('stopped',sum(r['starts']==2 for r in rr),'multiple',sum(r['unique']>1 for r in rr),
          'medoid',np.mean([r['medoid_RF']/(2*int(r['taxa'])-6) for r in rr]))
    if name=='mix':
        print('max_error',max(r['abs_error'] for r in rr))


if __name__=='__main__':
    for group in sys.argv[1:]:
        panel(group)

"""Prepare and independently check the 0.7.0 protein validation panel."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import urllib.request

from Bio import Phylo, SeqIO
from Bio.Phylo.Newick import Clade, Tree
import numpy as np
from scipy.linalg import expm
from scipy.special import logsumexp

from validate_phyrust import classes, splits

ROOT = Path(__file__).resolve().parents[1]
AA = 'ARNDCQEGHILKMFPSTWYV'
URLS = ['https://raw.githubusercontent.com/cran/phangorn/1deb35d9618688613e0947eff6521e3334005f7c/data/',
        'https://raw.githubusercontent.com/abacus-gene/paml/4c7902fe972737ef5e80bb18f159a6e6acace3d3/examples/mtCDNA/']


def prepare(d):
    d.mkdir(exist_ok=True, parents=True)
    for line, url in zip((ROOT/'docs/validation/panel-070/inputs.sha256').read_text().splitlines(), URLS, strict=True):
        digest, name = line.split()
        path = d/name
        if not path.exists():
            urllib.request.urlretrieve(url+name, path)
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    if not (d/'chloroplast.fa').exists():
        subprocess.run(['Rscript','--vanilla',ROOT/'scripts/panel7.R'],cwd=d,check=True)
    lines = (d/'mtCDNApri.aa').read_text().splitlines()
    (d/'primates.fa').write_text(''.join(f'>{k}\n{s}\n' for k,s in (x.split() for x in lines[1:] if x.strip())))
    rng = np.random.default_rng(71)
    rates = rng.choice([r for r,_ in classes(.8,0)],500)
    rows = {}
    def evolve(i,n,parent):
        prob = -np.expm1(-20/19*rates*.04)
        seq = np.where(rng.random(500)<prob,rng.integers(20,size=500),parent)
        node = Clade(branch_length=.04)
        if n == 1:
            node.name = f'T{i:03d}'
            rows[node.name] = ''.join(AA[v] for v in seq)
        else:
            h = n//2
            node.clades = [evolve(i,h,seq),evolve(i+h,n-h,seq)]
        return node
    truth = Tree(root=evolve(0,100,rng.integers(20,size=500)))
    Phylo.write(truth,d/'truth.nwk','newick')
    (d/'sim.fa').write_text(''.join(f'>{k}\n{rows[k]}\n' for k in rng.permutation(list(rows))))
    for name,n,m in [('sim',100,500),('primates',7,3331),('chloroplast',19,5144)]:
        rows = list(SeqIO.parse(d/(name+'.fa'),'fasta'))
        assert len(rows)==n and all(len(r.seq)==m and set(str(r.seq))<=set(AA) for r in rows)


def run(d,name,model):
    key = name+'-'+model
    p = d/(key+'.fa')
    p.write_bytes((d/(name+'.fa')).read_bytes())
    with (d/(key+'.log')).open('w') as stream:
        subprocess.run(['/usr/bin/time','-f','%e %M','-o',d/(key+'.cost'),ROOT/'bin/phyrust',p,
                        '--model', model,'--datatype','aa','--threads','6'],stdout=stream,check=True)


if __name__ == '__main__' and sys.argv[1]=='prepare':
    prepare(Path(sys.argv[2]))
if __name__ == '__main__' and sys.argv[1]=='run':
    run(Path(sys.argv[2]),sys.argv[3],sys.argv[4])


def rescore(tree, rows, model, stats, suffix, tip_states=None):
    base = model.split('+')[0]
    if base=='POISSON':
        rates = np.ones(190)
        pi = np.full(20,.05)
    else:
        rates = np.fromstring((ROOT/'phyrust/matrices'/(base.lower()+'.dat')).read_text(),sep=' ')
        pi = rates[190:]
        rates = rates[:190]
    if '+F' in model:
        pi = np.maximum(1e-6,np.bincount(np.concatenate(list(rows.values())),minlength=20))
    pi /= pi.sum()
    np.testing.assert_allclose(pi, json.loads(stats['frequencies'+suffix]),atol=1e-12,rtol=0)
    q = np.zeros((20,20))
    q[np.tril_indices(20,-1)] = rates
    q = (q+q.T)*pi
    np.fill_diagonal(q,-q.sum(axis=1))
    q /= -pi@q.diagonal()
    def prune(node,rate):
        if node.is_terminal():
            return (np.eye(20) if tip_states is None else tip_states)[rows[node.name]],0.
        x,off = 1.,0.
        for child in node.clades:
            y,s = prune(child,rate)
            x = x*(y@expm(q*rate*child.branch_length).T)
            off += s
        scale=x.sum(axis=1)
        scale[scale==0]=1.
        return x/scale[:,None],off+np.log(scale)
    terms=[]
    for rate,w in classes(float(stats.get('gamma'+suffix,0)),float(stats.get('pinv'+suffix,0))):
        x,offset = prune(tree.root,rate)
        with np.errstate(divide='ignore'):
            terms.append(np.log(x@pi)+offset+np.log(w))
    return logsumexp(terms,axis=0).sum()


def verify(d,key):
    p=d/(key+'.fa')
    rows={r.id:np.array([AA.index(c) for c in str(r.seq)]) for r in SeqIO.parse(p,'fasta')}
    tree=Phylo.read(str(p)+'.phyrust.treefile','newick')
    assert sorted(rows)==sorted(t.name for t in tree.get_terminals())
    lines=Path(str(p)+'.phyrust.stats').read_text().splitlines()
    stats=dict(line.split('=',1) for line in lines)
    model=stats['model']
    label=model
    if key=='parts':
        score=0.
        names=[]
        for section,r in [('left',slice(0,1600)),('right',slice(1600,None))]:
            m,n,v=stats['partition.'+section].split('\t')
            part={k:x[r] for k,x in rows.items()}
            assert len(next(iter(part.values())))==int(n)
            partial=rescore(tree,part,m,stats,'.'+section)
            assert abs(partial-float(v))<.001
            score+=partial
            names.append(m)
        label='/'.join(names)
        assert len(list(Phylo.parse(str(p)+'.phyrust.boot','newick')))==2
    else:
        score=rescore(tree,rows,model,stats,'')
    candidates=[x.split('=',1)[1].split('\t') for x in lines if x.startswith('candidate=')]
    if key.endswith('AUTO-BIC') or key=='parts':
        assert len(candidates)==len(set(x[0] for x in candidates))==24
        assert min(candidates,key=lambda x:float(x[-1]))[0].split(':')[-1]==label.split('/')[0]
        size=1600 if key=='parts' and stats.get('selection_basis')=='fixed-NJ' else len(next(iter(rows.values())))
        for m,v,k,_,_,bic in candidates:
            assert abs(float(bic)-(np.log(size)*int(k)-2*float(v)))<1e-6
    error=abs(score-float(stats['lnL']))
    assert error<.001,(key,error)
    rf=''
    if key.startswith('sim-'):
        rf=len(splits(tree)^splits(Phylo.read(d/'truth.nwk','newick')))
    seconds,rss=(d/(key+'.cost')).read_text().split()
    return dict(run=key,model=label,taxa=len(rows),sites=len(next(iter(rows.values()))),
                lnL=stats['lnL'],scipy_abs=error,rf=rf,seconds=seconds,peak_KiB=rss)


if __name__=='__main__' and sys.argv[1]=='verify':
    d=Path(sys.argv[2])
    keys=['primates-AUTO-BIC','primates-LG+F+I+G4','chloroplast-AUTO-BIC','chloroplast-LG+F+I+G4','parts','sim-POISSON+G4']
    for i,key in enumerate(keys):
        row=verify(d,key)
        if not i:
            writer=csv.DictWriter(sys.stdout,fieldnames=row,lineterminator='\n')
            writer.writeheader()
        writer.writerow(row)


def dna_check(d):
    from validate_phyrust import rescore as dna_score
    prefix=str(d/'dna.fa.phyrust.')
    tree=Phylo.read(prefix+'treefile','newick')
    lines=Path(prefix+'stats').read_text().splitlines()
    result=dict(x.split('=',1) for x in lines)
    scores=[x.split('=',1)[1].split('\t') for x in lines if x.startswith('candidate=')]
    assert len(scores)==24
    assert min(scores,key=lambda x:float(x[4]))[0]=='first:'+result['partition.first'].split('\t')[0]
    total=0.
    for key in ('first','third'):
        pi,rates=result['parameters.'+key].split('\t')
        pars=dict(frequencies=pi,rates=json.dumps([json.loads(rates)[i] for i in [0,1,3,2,4,5]]),
                  gamma=result.get('gamma.'+key,0),pinv=result.get('pinv.'+key,0))
        rows={r.id:np.array(['ACGT'.index(c) for i,c in enumerate(str(r.seq))
                            if (i%3==2)==(key=='third')]) for r in SeqIO.parse(d/'dna.fa','fasta')}
        score=dna_score(rows,tree,pars)
        assert abs(score-float(result['partition.'+key].split('\t')[2]))<.001
        print(key,score)
        total+=score
    assert abs(total-float(result['lnL']))<.001
    print('total',total,'error',abs(total-float(result['lnL'])))


if __name__=='__main__' and sys.argv[1]=='dna':
    dna_check(Path(sys.argv[2]))


def compare_iqtree(d):
    """Compare completed independent searches using the selected protein models."""
    import re
    for name in ('primates', 'chloroplast'):
        stem = d / (name+'-AUTO-BIC.fa')
        if stem.read_bytes() != (d/(name+'.fa')).read_bytes():
            raise ValueError(f'FASTA mismatch for {name}')
        stats = dict(x.split('=', 1) for x in Path(str(stem)+'.phyrust.stats').read_text().splitlines())
        report = (d/f'iq-{name}.iqtree').read_text()
        iq = float(re.search(r'Log-likelihood of the tree: ([-.0-9]+)',report)[1])
        if f"-m {stats['model']} " not in (d/f'iq-{name}.log').read_text():
            raise ValueError(f'model mismatch for {name}')
        t = Phylo.read(str(stem)+'.phyrust.treefile','newick')
        u = Phylo.read(d/f'iq-{name}.treefile','newick')
        if sorted(x.name for x in t.get_terminals()) != sorted(x.name for x in u.get_terminals()):
            raise ValueError(f'taxon mismatch for {name}')
        yield dict(dataset=name, model=stats['model'], phyrust=stats['lnL'], iqtree=iq,
                   rf=len(splits(t)^splits(u)))


if __name__=='__main__' and sys.argv[1]=='iq':
    out=csv.DictWriter(sys.stdout,fieldnames=['dataset','model','phyrust','iqtree','rf'],lineterminator='\n')
    out.writeheader()
    out.writerows(compare_iqtree(Path(sys.argv[2])))

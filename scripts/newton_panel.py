"""Paired, unequal-branch protein simulations and isolated ML searches."""
from pathlib import Path
import shutil
import sys
import numpy as np
from Bio import Phylo
from Bio.Phylo.Newick import Clade, Tree
from scipy.linalg import expm
from panel7 import ROOT, AA, classes
from memory_panel import run

REAL = {'fn3':'large', 'Pkinase':'large', 'chloroplast':'panel7', 'primates':'panel7'}
MASKS = ['complete','random','block']


def simulate(root, model, seed, n=48, sites=160):
    rng = np.random.default_rng(seed)
    data = np.fromstring((ROOT/'phyrust/matrices'/(model.lower()+'.dat')).read_text(), sep=' ')
    pi = data[190:]/data[190:].sum()
    q = np.zeros((20,20))
    q[np.tril_indices(20,-1)] = data[:190]
    q = (q+q.T)*pi
    np.fill_diagonal(q,-q.sum(axis=1))
    q /= -pi@q.diagonal()
    lengths = [.008,.04,.16,.48]
    cdf = np.array([[expm(t*r*q).cumsum(axis=1) for r,_ in classes(.6,0.)] for t in lengths])
    cats = rng.integers(4,size=sites)
    rows = {}

    def evolve(i, count, parent):
        k = rng.integers(4)
        seq = (rng.random((sites,1)) > cdf[k,cats,parent,:-1]).sum(axis=1)
        node = Clade(branch_length=lengths[k])
        if count == 1:
            node.name = f'T{i:04d}'
            rows[node.name] = np.array(list(AA))[seq]
        else:
            h = rng.integers(1,count)
            node.clades = [evolve(i,h,seq), evolve(i+h,count-h,seq)]
        return node

    tree = Tree(root=evolve(0,n,rng.choice(20,sites,p=pi)))
    order = rng.permutation(list(rows))
    missing = sites//4
    for kind in MASKS:
        folder = root/f'{model}-{seed}-{kind}'
        folder.mkdir(parents=True,exist_ok=True)
        Phylo.write(tree,folder/'truth.nwk','newick')
        with (folder/'input.fa').open('w') as stream:
            for name in order:
                row = rows[name].copy()
                if kind == 'random':
                    row[rng.choice(sites,missing,replace=False)] = '-'
                elif kind == 'block':
                    start = rng.integers(sites-missing+1)
                    row[start:start+missing] = '-'
                stream.write(f">{name}\n{''.join(row)}\n")


def cases(root, series):
    for model in ['LG','WAG']:
        if series == 'real':
            for key, base in REAL.items():
                folder = root/f'{model}-{key}'
                if not (folder/'input.fa').exists():
                    folder.mkdir(parents=True,exist_ok=True)
                    shutil.copyfile(ROOT/'build'/base/(key+'.fa'),folder/'input.fa')
                yield folder,model,key
        elif series == 'sim':
            for seed in range(170000,170005):
                if not (root/f'{model}-{seed}-block/input.fa').exists():
                    simulate(root,model,seed)
                for kind in MASKS:
                    yield root/f'{model}-{seed}-{kind}',model,kind
        else:
            raise ValueError(series)


if __name__ == '__main__':
    dest, group, *engines = sys.argv[1:]
    for folder, mod, scenario in cases(Path(dest).resolve(), group):
        for program in engines:
            if program.endswith('-spr') and scenario not in ['fn3','Pkinase']:
                continue
            print(folder.name,program,flush=True)
            run(folder,mod,program.removesuffix('-spr'),
                search='SPR' if program.endswith('-spr') else 'NNI')

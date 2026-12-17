"""Simulate balanced protein trees with known invariant fraction and gamma shape."""
from pathlib import Path
import sys
import numpy as np
from Bio import Phylo
from Bio.Phylo.Newick import Clade, Tree
from panel7 import AA, classes


def simulate(folder, n, sites, alpha=.8, pinv=.3, seed=None, length=.04):
    rng = np.random.default_rng(20261216+n if seed is None else seed)
    mixture = classes(alpha, pinv)
    rates = rng.choice([r for r, _ in mixture], sites, p=[p for _, p in mixture])
    prob = -np.expm1(-20/19*rates*length)
    rows = {}

    def evolve(i, count, parent):
        seq = np.where(rng.random(sites)<prob, rng.integers(20, size=sites), parent)
        node = Clade(branch_length=length)
        if count == 1:
            node.name = f'T{i:03d}'
            rows[node.name] = ''.join(AA[v] for v in seq)
        else:
            h = count//2
            node.clades = [evolve(i,h,seq), evolve(i+h,count-h,seq)]
        return node

    tree = Tree(root=evolve(0,n,rng.integers(20,size=sites)))
    Phylo.write(tree, folder/f'{n}.nwk', 'newick')
    (folder/f'{n}.fa').write_text(''.join(f'>{k}\n{rows[k]}\n' for k in rng.permutation(list(rows))))


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    dest.mkdir(exist_ok=True, parents=True)
    for count in (200, 350, 500):
        simulate(dest, count, 128)
    simulate(dest, 12, 3000)
    (dest/'long').mkdir(exist_ok=True)
    simulate(dest/'long', 200, 500)

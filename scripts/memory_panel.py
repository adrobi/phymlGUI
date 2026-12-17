"""Reproducible, matched AA+G4 simulations and one isolated search per command."""
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
from scipy.linalg import expm
from Bio import Phylo
from Bio.Phylo.Newick import Clade, Tree
from panel7 import ROOT, AA, classes


def generate(folder, model, n, sites=128, seed=None):
    folder.mkdir(exist_ok=True, parents=True)
    data = np.fromstring((ROOT/'phyrust/matrices'/(model.lower()+'.dat')).read_text(), sep=' ')
    pi = data[190:] / data[190:].sum()
    q = np.zeros((20, 20))
    q[np.tril_indices(20, -1)] = data[:190]
    q = (q + q.T) * pi
    np.fill_diagonal(q, -q.sum(axis=1))
    q /= -pi @ q.diagonal()
    rng = np.random.default_rng(150000+n if seed is None else seed)
    cdf = np.array([expm(.08*r*q).cumsum(axis=1) for r, _ in classes(.8, 0.)])
    category = rng.integers(4, size=sites)
    rows = {}

    def evolve(i, count, parent):
        seq = (rng.random((sites, 1)) > cdf[category, parent, :-1]).sum(axis=1)
        node = Clade(branch_length=.08)
        if count == 1:
            node.name = f'T{i:04d}'
            rows[node.name] = ''.join(AA[v] for v in seq)
        else:
            h = count // 2
            node.clades = [evolve(i, h, seq), evolve(i+h, count-h, seq)]
        return node

    tree = Tree(root=evolve(0, n, rng.choice(20, sites, p=pi)))
    Phylo.write(tree, folder/'truth.nwk', 'newick')
    (folder/'input.fa').write_text(''.join(f'>{k}\n{rows[k]}\n' for k in rng.permutation(list(rows))))


def run(folder, model, engine, *, search="NNI"):
    out = folder/(engine if search == "NNI" else engine+"-spr")
    if (out/"cost").exists():
        return  # Do not overwrite or duplicate an existing measurement.
    out.mkdir(exist_ok=True)
    path = shutil.copyfile(folder/'input.fa', out/'in.fa')
    m = model+'+G4'
    if engine == 'iq':
        args = [ROOT/'bin/iqtree2', '-s', path, '-st', 'AA', '-m', m, '-T', '4',
                '-seed', '42', '-fast', '-keep-ident', '--prefix', out/'result', '-redo']
    elif engine == 'rax':
        args = [ROOT/'bin/raxml-ng', '--fast', '--msa', path, '--model', m, '--threads', '4',
                '--seed', '42', '--prefix', out/'result', '--redo']
    else:
        args = [folder.parent/engine, path, '--datatype', 'aa', '--model', m, '--threads', '4', '--search', search]
    with (out/'stdout').open('w') as stream:
        subprocess.run(['/usr/bin/time', '-f', '%e %M', '-o', out/'cost', *args],
                       stdout=stream, stderr=subprocess.STDOUT, check=True)


if __name__ == '__main__':
    dest, engine, model, size = sys.argv[1:]
    case = Path(dest).resolve()/(model+size)
    if engine == 'prepare':
        generate(case, model, int(size))
    else:
        run(case, model, engine)

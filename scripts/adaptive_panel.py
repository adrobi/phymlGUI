"""Generate paired SPR benchmarks and run one case per isolated directory."""
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
from Bio import Phylo
from joint_panel import simulate as protein
from validate_phyrust import simulate as dna

ROOT = Path(__file__).resolve().parents[1]
SHORT = {f'p{n}_{r}': (n, 128 if n==500 else 96, 120000+100*n+r, 'POISSON')
         for n in (100,200,500) for r in range(5 if n==500 else 10)}
LONG = {'dna': (1000,1200,221001,'JC69'), 'protein': (1000,1024,221002,'POISSON+I')}
STRESS = {'s'+key[1:]: (n,48,seed+300000,model) for key,(n,_,seed,model) in SHORT.items()}
CASES = {**SHORT, **LONG, **STRESS}


def generate(d):
    for key,(n,m,seed,model) in CASES.items():
        folder=d/'inputs'/key
        folder.mkdir(parents=True,exist_ok=True)
        if model=='JC69':
            rows,tree=dna(n,m,seed,0.,0.,.04)
            Phylo.write(tree,folder/'truth.nwk','newick')
            rng=np.random.default_rng(seed)
            (folder/'input.fa').write_text(''.join(f'>{k}\n'+''.join('ACGT'[i] for i in rows[k])+'\n'
                                                    for k in rng.permutation(list(rows))))
        else:
            protein(folder,n,m,alpha=0.,pinv=.5 if '+I' in model else 0.,seed=seed,length=.15 if key in STRESS else .04)
            (folder/f'{n}.fa').replace(folder/'input.fa')
            (folder/f'{n}.nwk').replace(folder/'truth.nwk')


def run(d,mode,key):
    out=d/mode/key
    out.mkdir(parents=True,exist_ok=True)
    model=CASES[key][-1]
    source=shutil.copyfile(d/'inputs'/key/'input.fa',out/'input.fa')
    if mode=='iq':
        cmd=[ROOT/'bin/iqtree2','-s',source,'-m','JC' if model=='JC69' else model,
             '-st','DNA' if model=='JC69' else 'AA','-T','2','-seed','42','-fast','--prefix',out/'iq','-redo']
    else:
        cmd=[d/'base' if mode=='old' else ROOT/'bin/phyrust',source,'--model',model,
             '--threads','1','--search','SPR','--datatype','nt' if model=='JC69' else 'aa']
    with (out/'output.log').open('w') as stream:
        subprocess.run(['/usr/bin/time','-f','%e %M','-o',out/'cost',*cmd],
                       stdout=stream,stderr=subprocess.STDOUT,check=True)
    print(mode,key,(out/'cost').read_text().strip(),flush=True)


if __name__=='__main__':
    dest=Path(sys.argv[1]).resolve()
    mode=sys.argv[2]
    if mode=='prepare':
        generate(dest)
    else:
        for key in sys.argv[3:] or CASES:
            run(dest,mode,key)

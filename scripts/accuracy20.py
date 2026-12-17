"""Holdout panel. Run from repository root with OPENBLAS_NUM_THREADS=1."""
import csv
import hashlib
import os
import random
import resource
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from Bio import Phylo
from check_scale import splits
from newton_panel import simulate, ROOT

ROOT = Path(ROOT)
WORK = ROOT/'build/accuracy'
BIN = ROOT/'bin'


def limit():
    cpu = 90 if EXTEND else 15
    resource.setrlimit(resource.RLIMIT_CPU, (cpu, cpu+1))


EXTEND = os.getenv('ACCURACY_RETRY') == '1'



def case(i):
    seed = 854000+i
    n, sites = [(6, 32), (8, 48)][i//2 % 2]
    model = ['LG', 'WAG'][i % 2]
    mask = ['random', 'block', 'complete'][i//4 % 3]
    if i>=3000:
        n, sites = [(12,72),(24,96)][i//2 % 2]
    elif i>=2000:
        model = 'LGWAG'
        n, sites = 8, 64
    folder = WORK/f'{model}-{seed}-{mask}'
    if not (folder/'input.fa').exists():
        if model=='LGWAG':
            # Identical generator streams give the same topology, branch lengths,
            # rate categories and masks. Pick one process per independent site.
            sources=[]
            for component in ['LG','WAG']:
                simulate(WORK,component,seed,n,sites)
                sources.append(WORK/f'{component}-{seed}-{mask}')
            left,right=sources
            truth=(left/'truth.nwk').read_bytes()
            assert truth==(right/'truth.nwk').read_bytes()
            rng=random.Random(seed+1000000)
            select=[rng.randrange(2) for _ in range(sites)]
            lines=[]
            for x,y in zip(*[(d/'input.fa').read_text().splitlines() for d in sources],strict=True):
                if x.startswith('>'):
                    assert x==y
                    lines.append(x)
                else:
                    lines.append(''.join((x,y)[j][k] for k,j in enumerate(select)))
            folder.mkdir(exist_ok=True)
            (folder/'truth.nwk').write_bytes(truth)
            (folder/'input.fa').write_text('\n'.join(lines)+'\n')
        else:
            simulate(WORK, model, seed, n, sites)
    raw = (folder/'input.fa').read_bytes()
    lines = raw.decode().splitlines()
    labels = {s[1:]: j for j,s in enumerate(lines[::2])}
    truth = splits(Phylo.read(folder/'truth.nwk','newick'), labels)
    m = model+'+G4'
    commands = {
        'iq': (BIN/'iqtree2', f'-s in.fa -st AA -m {m} -T 1 -seed {seed} -keep-ident -redo', 'in.fa.treefile'),
        'rax': (BIN/'raxml-ng', f'--search --msa in.fa --model {m} --threads 1 --tree pars{{3}} --seed {seed} --redo','in.fa.raxml.bestTree'),
        'phyml': (BIN/'phyml', f'-i in.phy -d aa -m {model} -f m -a e -c 4 -b 0 --r_seed {seed} --quiet','in.phy_phyml_tree.txt'),
    }
    for key, name, extra in [('base','base',''),('adaptive','new','--guided'),('mix','new','--guided')]:
        target = 'LGWAG+G4' if key == 'mix' else m
        commands[key] = (WORK/name, f'in.fa --model {target} --search SPR --threads 1 --starts 3 {extra}','in.fa.phyrust.treefile')
    for single in ('LG','WAG'):
        commands[single]=(WORK/'new', f'in.fa --model {single}+G4 --search SPR --threads 1 --starts 3 --guided','in.fa.phyrust.treefile')
    order = sys.argv[4:]
    random.Random(seed).shuffle(order)
    results = []
    for key in order:
        exe, flags, tree = commands[key]
        out = folder/key
        out.mkdir(exist_ok=True)
        if EXTEND:
            if not (out/'status').exists():
                raise RuntimeError(f'missing original run {out}')
            if (out/'status').read_text().split()[0] in ('-24','timeout','-9'):
                out=folder/(key+'-90')
                out.mkdir(exist_ok=True)
        if not (out/'status').exists():
            (out/'in.fa').write_bytes(raw)
            (out/'in.phy').write_text(f'{n} {sites}\n'+''.join(
                f'{k}  {v}\n' for k,v in zip(labels,lines[1::2])))
            start = time.monotonic()
            with (out/'log').open('w') as stream:
                try:
                    code = subprocess.run([exe,*flags.split()],cwd=out,stdin=subprocess.DEVNULL,
                        stdout=stream,stderr=subprocess.STDOUT,timeout=180 if EXTEND else 60,preexec_fn=limit).returncode
                except subprocess.TimeoutExpired:
                    code = 'timeout'
            (out/'status').write_text(f'{code} {time.monotonic()-start:.4f}')
        code, elapsed = (out/'status').read_text().split()
        rf = ''
        if code == '0':
            try:
                rf = len(truth ^ splits(Phylo.read(out/tree,'newick'), labels))
            except (AssertionError, ValueError, OSError, TypeError):
                code = 'invalid'
        results.append(dict(seed=seed,taxa=n,sites=sites,model=model,mask=mask,engine=key,
            status=code,seconds=elapsed,RF=rf,nRF=rf/(2*n-6) if rf!='' else '',
            sha256=hashlib.sha256(raw).hexdigest()))
    return results


if __name__ == '__main__':
    os.environ['OMP_NUM_THREADS']='1'
    with ProcessPoolExecutor(int(sys.argv[3])) as pool:
        for j, rows in enumerate(pool.map(case, range(int(sys.argv[1]),int(sys.argv[2])))):
            if not j:
                writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator='\n')
                writer.writeheader()
            writer.writerows(rows)
            sys.stdout.flush()

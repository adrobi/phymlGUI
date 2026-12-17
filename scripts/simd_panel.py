"""SPR regression across old, portable and runtime-selected builds."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

from Bio import Phylo
from check_memory_panel import read_fit
from check_newton_panel import alignment
from check_scale import splits
from panel7 import AA, rescore
from spr500 import cases
import numpy as np


def run(root, case):
    folder, model, _, _ = case
    for mode in ('old', 'portable', 'new'):
        out = root/folder.name/mode
        if (out/'in.fa.phyrust.stats').is_file():
            continue
        out.mkdir(parents=True)
        shutil.copyfile(folder/'input.fa',out/'in.fa')
        env = dict(os.environ)
        env.pop('PHYRUST_PORTABLE', None)
        if mode=='portable':
            env['PHYRUST_PORTABLE']='1'
        binary = root/('old' if mode=='old' else 'new')
        with (out/'stdout').open('w') as stream:
            subprocess.run([binary,'in.fa','--model',model+'+G4','--datatype','aa',
                            '--search','SPR','--threads','1'],env=env,cwd=out,check=True,
                           stdout=stream,stderr=subprocess.STDOUT)


def verify(root, case):
    folder, model, scenario, seed = case
    raw = (folder/'input.fa').read_bytes()
    rows = alignment(folder)
    labels = {key:i for i,key in enumerate(rows)}
    truth = splits(Phylo.read(folder/'truth.nwk','newick'),labels)
    tips = np.zeros((256,20))
    for j,c in enumerate(AA):
        tips[ord(c),j]=1
    tips[ord('-')]=1
    result = dict(seed=seed, model=model, mask=scenario, sha256=hashlib.sha256(raw).hexdigest())
    for mode in ('old','portable','new'):
        out = root/folder.name/mode
        if (out/'in.fa').read_bytes()!=raw:
            raise ValueError(out)
        stats = dict(x.split('=',1) for x in (out/'in.fa.phyrust.stats').read_text().splitlines())
        if (stats['model'],stats['search'],stats['starts'])!=(model+'+G4','SPR','1'):
            raise ValueError(out)
        path, score, _ = read_fit(out,mode)
        tree = Phylo.read(path,'newick')
        topology = splits(tree,labels)
        value = rescore(tree,rows,model+'+G4',stats,'',tips)
        if not abs(float(score)-value)<1e-6:
            raise ValueError((out,score,value))
        if mode=='old':
            before = path.read_bytes()
            reference = topology
            result['RF_truth']=len(truth^topology)
        result[mode+'_lnL']=score
        result[mode+'_error']=abs(float(score)-value)
        if mode!='old':
            result[mode+'_RF']=len(reference^topology)
            result[mode+'_same_tree']=path.read_bytes()==before
    return result


if __name__=='__main__':
    source,dest,mode,workers = sys.argv[1:]
    panel = [c for c in cases(Path(source).resolve()) if c[3] is not None]
    root = Path(dest).resolve()
    with ThreadPoolExecutor(int(workers)) as pool:
        if mode=='run':
            list(pool.map(lambda c: run(root,c),panel))
        elif mode=='check':
            rows = list(pool.map(lambda c: verify(root,c),panel))
            if len({r['sha256'] for r in rows})!=500:
                raise ValueError('incomplete panel')
            writer=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)

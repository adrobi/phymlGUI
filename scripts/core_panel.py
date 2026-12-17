"""Rotated repeats on long proteins and paired simulation checks."""
import csv
from pathlib import Path
import shutil
import subprocess
import sys
from Bio import Phylo
from check_newton_panel import alignment, check
from check_scale import splits
from panel7 import ROOT

ENGINES = ['old-spr','new-spr','iq','rax']


def real(root):
    for name in ['primates','chloroplast']:
        for base in ['LG','WAG']:
            for index in range(3):
                yield root/f'{name}-{base}-{index}', name, base, index


def run(root, folder, engine, base):
    out = folder/engine
    out.mkdir()
    shutil.copyfile(folder/'input.fa',out/'in.fa')
    model = base+'+G4'
    start = folder/'start.nwk'
    if engine=='iq':
        args = [ROOT/'bin/iqtree2','-s','in.fa','-st','AA','-m',model,'-T','4',
                '-seed','42','-fast','-keep-ident','-t',start,'--prefix','result']
    elif engine=='rax':
        args = [ROOT/'bin/raxml-ng','--fast','--msa','in.fa','--model',model,
                '--threads','4','--seed','42','--tree',start,'--prefix','result']
    else:
        args = [root/engine.split('-')[0],'in.fa','--model',model,'--datatype','aa',
                '--threads','4','--search','SPR']
    with (out/'stdout').open('w') as stream:
        subprocess.run(['/usr/bin/time','-f','%e %M','-o','cost','timeout','1200',
                        'taskset','-c','8-11',*args],cwd=out,stdout=stream,
                       stderr=subprocess.STDOUT,check=True)
    print(folder.name,engine,(out/'cost').read_text().strip(),flush=True)


def series(root):
    for folder, name, base, i in real(root):
        folder.mkdir()
        shutil.copyfile(ROOT/'build/panel7'/f'{name}.fa',folder/'input.fa')
        starts = [subprocess.check_output([root/e,folder/'input.fa','--model',base+'+G4',
                                           '--nj-only']) for e in ('old','new')]
        if starts[0]!=starts[1]:
            raise ValueError('NJ mismatch')
        (folder/'start.nwk').write_bytes(starts[0])
        for e in ENGINES[i:]+ENGINES[:i]:
            run(root,folder,e,base)


def verify(root):
    for folder,name,base,i in real(root):
        labels = {key:j for j,key in enumerate(alignment(folder))}
        start = folder/'start.nwk'
        if (f'Reading input tree file {start}' not in (folder/'iq/stdout').read_text()
            or splits(Phylo.read(start,'newick'),labels)!=splits(
                Phylo.read(folder/'rax/result.raxml.startTree','newick'),labels)):
            raise ValueError(folder)
        for row in check(folder,base,name,ENGINES,all_spr=True):
            yield row


if __name__ == '__main__':
    dest, mode = sys.argv[1:]
    root = Path(dest).resolve()
    if mode=='run':
        series(root)
    elif mode=='check':
        rows = list(verify(root))
        writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

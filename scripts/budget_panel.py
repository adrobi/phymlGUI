"""Common three-start protein panel. Linux with GNU time and timeout."""
from pathlib import Path
import shutil
import subprocess
import sys
import time

from memory_panel import ROOT, generate

SIZES = (1000, 500, 250, 100)
LIMIT = 1200


def run(folder, engine, model, cpus):
    parent = folder/engine
    parent.mkdir()
    deadline = time.monotonic() + LIMIT
    for i in range(3 if engine in ('iq','rax') else 1):
        out = parent
        if engine in ('iq','rax'):
            out = parent/str(i)
            out.mkdir()
        shutil.copyfile(folder/'input.fa',out/'in.fa')
        start = folder/f'start{i}.nwk'
        if engine == 'iq':
            args = [ROOT/'bin/iqtree2','-s','in.fa','-st','AA','-m',model,'-T','4',
                    '-seed',str(42+i),'-fast','-keep-ident','-t',start,'--prefix','result']
        elif engine == 'rax':
            args = [ROOT/'bin/raxml-ng','--fast','--msa','in.fa','--model',model,
                    '--threads','4','--seed',str(42+i),'--tree',start,'--prefix','result']
        else:
            args = [folder.parent/engine,'in.fa','--datatype','aa','--model',model,
                    '--search','SPR','--starts','3','--threads','4']
        left = deadline - time.monotonic()
        if left <= 0:
            (out/'status').write_text('124\n')
            return
        with (out/'stdout').open('w') as stream:
            result = subprocess.run(['/usr/bin/time','-f','%e %M %U %S','-o','cost',
                                     'timeout','-k','5',str(left),'taskset','-c',cpus,*args],
                                    cwd=out,stdout=stream,stderr=subprocess.STDOUT)
        (out/'status').write_text(f'{result.returncode}\n')
        print(folder.name,engine,i,result.returncode,(out/'cost').read_text().strip(),flush=True)
        if result.returncode == 124:
            return
        result.check_returncode()


if __name__ == '__main__':
    dest, base, *modes = sys.argv[1:]
    for mode in modes:
        for n in SIZES:
            folder = Path(dest).resolve()/str(n)
            if mode == 'prepare':
                generate(folder,base,n,96,(920000 if base=='LG' else 930000)+n)
            else:
                run(folder,mode,base+'+G4','0-3' if mode=='old' else '4-7')

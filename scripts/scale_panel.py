"""Generate and run protein scaling cases with identical seeds across binaries."""
from pathlib import Path
import shutil
import sys
import subprocess
from joint_panel import simulate

ROOT=Path(__file__).resolve().parents[1]
CASES={'a500':(500,1024),'a1000':(1000,1024),'a2500':(2500,128),
       'a5000':(5000,128),'long5000':(5000,1024),'long100':(100,4096),'long1000':(1000,4096),'long2500':(2500,1024),'gamma':(250,1024)}


def prepare(d):
    src=d/'inputs'
    src.mkdir(exist_ok=True,parents=True)
    for name,(n,length) in CASES.items():
        simulate(src,n,length,alpha=.8 if name=='gamma' else 0.,pinv=0.,seed=130000+n+length)
        for ext in ('.fa','.nwk'):
            (src/(str(n)+ext)).replace(src/(name+ext))


def run(d,mode,name):
    out=d/mode
    out.mkdir(exist_ok=True,parents=True)
    fa=shutil.copyfile(d/'inputs'/(name+'.fa'),out/(name+'.fa'))
    exe=d/'base' if mode.startswith('old') else ROOT/'bin/phyrust'
    model='POISSON+G4' if name=='gamma' else 'POISSON'
    args=[exe,fa,'--model',model,'--datatype','aa','--threads','4']
    if mode=='iq':
        args=[ROOT/'bin/iqtree2','-s',fa,'-m',model,'-st','AA','-T','4','-seed','42',
              '-fast','--prefix',out/name,'-redo']
    if mode.endswith('nj'):
        args.append('--nj-only')
    cost=out/(name+'.cost')
    with (out/(name+('.stdout' if mode=='iq' else '.log'))).open('w') as stream:
        subprocess.run(['/usr/bin/time','-f','%e %M','-o',cost,*args],stdout=stream,check=True)
    print(mode,name,cost.read_text().strip(),flush=True)


if __name__=='__main__':
    dest=Path(sys.argv[1]).resolve()
    mode=sys.argv[2]
    if mode=='prepare':
        prepare(dest)
    else:
        for name in sys.argv[3:]:
            run(dest,mode,name)

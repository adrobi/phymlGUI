"""Prepare and benchmark fixed-model large trees, preserving input column order."""
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request
from Bio import AlignIO, SeqIO
from joint_panel import simulate

ROOT = Path(__file__).resolve().parents[1]
HMMER = 'EddyRivasLab/hmmer/9acd8b6758a0ca5d21db6d167e0277484341929b/tutorial/'
SOURCES = {
    'Pkinase.sto': HMMER+'Pkinase.sto',
    'fn3.sto': HMMER+'fn3.sto',
    'globins45.ali': 'biopython/biopython/6ba358c8b70394d5791d433ddb3da59d3ae504b7/Tests/Stockholm/globins45.ali',
    'lemurs.aa': 'abacus-gene/paml/4c7902fe972737ef5e80bb18f159a6e6acace3d3/examples/MouseLemurs/MouseLemurs.aa',
}
REAL = [Path(f).stem for f in SOURCES]
SIM = ['500','500b','750','1000']


def prepare(d):
    d.mkdir(exist_ok=True, parents=True)
    for line in (ROOT/'docs/validation/large-0110/inputs.sha256').read_text().splitlines():
        digest, name = line.split()
        path = d/name
        if not path.exists():
            urllib.request.urlretrieve('https://raw.githubusercontent.com/'+SOURCES[name], path)
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
        if path.suffix=='.aa':
            rows = [item.split() for item in path.read_text().split('>')[1:]]
            rows = [(r[0], ''.join(r[1:]).removesuffix('*').replace('?', 'X')) for r in rows]
            assert len(rows)==35 and all(len(seq)==604 for _,seq in rows)
        else:
            rows = [(r.id, str(r.seq).upper()) for r in AlignIO.read(path,'stockholm')]
        assert len(set(x for x,_ in rows))==len(rows)
        path.with_suffix('.fa').write_text(''.join(f'>S{i:03d}\n{seq}\n' for i,(_,seq) in enumerate(rows)))
        path.with_suffix('.tsv').write_text(''.join(f'S{i:03d}\t{x}\n' for i,(x,_) in enumerate(rows)))
    dna=d/'carnivores.fasta'
    if not dna.exists():
        urllib.request.urlretrieve(
            'https://raw.githubusercontent.com/beast-dev/beast-mcmc/4adc9c740adbe34147780f8cb71ee36723f039b2/examples/Data/carnivores.fasta', dna)
    assert hashlib.sha256(dna.read_bytes()).hexdigest()=='cc57b1763ffee2ef372320cf0f366f9a171400bc5586fe5f8d1fda9cc0a52de6'
    dna.with_suffix('.fa').write_text(''.join(f'>{r.id}\n{r.seq}\n' for r in SeqIO.parse(dna,'fasta')))
    for n in SIM:
        if n=='500b':
            extra=d/'replicate'
            extra.mkdir(exist_ok=True)
            simulate(extra,500,128,seed=81073)
            for ext in ('.fa','.nwk'):
                shutil.copyfile(extra/('500'+ext),d/('500b'+ext))
        else:
            simulate(d,int(n),128)


def run(d, mode, name):
    out=d/mode
    out.mkdir(exist_ok=True)
    model = 'JC69' if name=='carnivores' else 'LG+G4' if name in REAL else 'POISSON+I+G4'
    fa=d/(name+'.fa')
    if mode=='iq':
        cmd=[ROOT/'bin/iqtree2','-s',fa,'-m','JC' if model=='JC69' else model,'-T','4','-seed','42',
             '--prefix',out/name,'-redo']
        if model!='JC69':
            cmd.extend(['-st','AA'])
        if name in SIM:
            cmd.append('-fast')
    else:
        exe={'old':d/'base','new':ROOT/'bin/phyrust'}[mode]
        cmd=[exe,shutil.copyfile(fa,out/fa.name),'--model',model,'--threads','4']
        if model!='JC69':
            cmd.extend(['--datatype','aa'])
    with (out/(name+'.stdout')).open('w') as stream:
        subprocess.run(['/usr/bin/time','-f','%e %M','-o',out/(name+'.cost'),*cmd],
                       stdout=stream,stderr=subprocess.STDOUT,check=True)


if __name__=='__main__':
    folder=Path(sys.argv[1])
    if sys.argv[2]=='prepare':
        prepare(folder)
    else:
        for key in sys.argv[3:] or REAL+['carnivores']+SIM:
            run(folder,sys.argv[2],key)

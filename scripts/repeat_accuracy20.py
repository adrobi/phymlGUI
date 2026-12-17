"""Re-run the guided searches on the installed binary and compare outputs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/accuracy'


def repeat(row):
    folder=WORK/f"{row['model']}-{row['seed']}-{row['mask']}"
    old=folder/row['engine']
    if row['status']!='0':
        return
    with tempfile.TemporaryDirectory() as temp:
        dest=Path(temp)
        (dest/'in.fa').write_bytes((folder/'input.fa').read_bytes())
        subprocess.run([ROOT/'bin/phyrust','in.fa','--model',row['model']+'+G4',
                        '--search','SPR','--guided','--starts','3','--threads','1'],
                       cwd=dest,stdout=subprocess.DEVNULL,check=True)
        for suffix in ('treefile','ensemble.tsv','ensemble.nwk','medoid.nwk','signals.tsv','stats'):
            name='in.fa.phyrust.'+suffix
            def comparable(directory):
                return [line for line in (directory/name).read_bytes().splitlines()
                        if suffix!='stats' or not line.startswith(b'time=')]
            if comparable(old)!=comparable(dest):
                raise ValueError((folder,name))
    return 1


if __name__=='__main__':
    rows=[]
    for f in sys.argv[2:]:
        with (WORK/(f+'.csv')).open() as stream:
            rows.extend(r for r in csv.DictReader(stream) if r['engine'] in ('adaptive','mix'))
    with ThreadPoolExecutor(int(sys.argv[1])) as pool:
        print(sum(filter(None,pool.map(repeat,rows))),'matched',len(rows),'attempted')

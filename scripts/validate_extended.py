"""Reproduce the BEAST DNA panel. Run from project root with a fresh work directory."""
import hashlib
from pathlib import Path
import subprocess
import sys
import urllib.request

from Bio import AlignIO

REV = '4adc9c740adbe34147780f8cb71ee36723f039b2'
ROOT = Path(__file__).resolve().parents[1]
PANEL = ROOT / 'docs/empirical/extended/inputs.sha256'


def prepare(work):
    work.mkdir(parents=True, exist_ok=True)
    for line in PANEL.read_text().splitlines():
        digest, filename = line.split()
        path = work / filename
        if not path.exists():
            urllib.request.urlretrieve(
                f'https://raw.githubusercontent.com/beast-dev/beast-mcmc/{REV}/examples/Data/{filename}', path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(filename)
        alignment = AlignIO.read(path, 'nexus' if path.suffix == '.nex' else 'fasta')
        if len(set(r.id for r in alignment)) != len(alignment):
            raise ValueError('duplicate label')
        data = ''.join(f'>{r.id}\n{r.seq}\n' for r in alignment).encode()
        path.with_suffix('.fa').write_bytes(data)


def search(work):
    for path in sorted(work.glob('*.fa'), key=lambda p: p.stat().st_size):
        print(path.name, flush=True)
        with path.with_suffix('.log').open('w') as log:
            subprocess.run([ROOT/'bin/phyrust', path, '--model', 'JC69', '--threads', '1'],
                           check=True, stdout=log)
        for mode, extra in [('search', []), ('fixed', ['-te', str(path)+'.phyrust.treefile', '-blfix'])]:
            subprocess.run([ROOT/'bin/iqtree2', '-s', path, '-m', 'JC', '-T', '1', '-seed', '42',
                            '--prefix', str(path)+'.'+mode, '-redo', *extra],
                           check=True, stdout=subprocess.DEVNULL)


if __name__ == '__main__':
    folder = Path(sys.argv[1]).resolve()
    prepare(folder)
    search(folder)
    spr = folder/'spr'
    spr.mkdir(exist_ok=True)
    for path in folder.glob('*.fa'):
        copy = spr/path.name
        copy.write_bytes(path.read_bytes())
        subprocess.run([ROOT/'bin/phyrust', copy, '--model', 'JC69', '--search', 'SPR',
                        '--starts', '2', '--threads', '4'], check=True)

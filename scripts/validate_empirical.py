"""Reproduce the two empirical evaluations with pinned CRAN data and IQ-TREE."""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import tempfile
import time
import urllib.request

from Bio import Phylo, SeqIO

ROOT = Path(__file__).resolve().parents[1]
SOURCES = {
    'woodmouse': ('ape', '82676497f56768c119ce5ba600e7c8db9f4ca486', 'woodmouse.rda',
                  'b3ac9bee622802f334b3fd01e7fd66a0e6c1b4d9da77077bed742a41f7c9cfe6',
                  'c6b50763eea5d58aa472edddf4aad1681945b0e642b2b5f8cc1cda67bb42a367'),
    'yeast': ('phangorn', '1deb35d9618688613e0947eff6521e3334005f7c', 'yeast.RData',
              '091a94b9e17450fd1cc3c8aff9aa7f6843c9c05e3eca281eebac77f39e8a976f',
              '8df20ec893b91210979e9515ab92f4adef00d420a05c893c39e828be30afef66')
}


def prepare(folder):
    for repo, rev, filename, digest, _ in SOURCES.values():
        path = folder / filename
        if not path.exists():
            urllib.request.urlretrieve(f'https://raw.githubusercontent.com/cran/{repo}/{rev}/data/{filename}', path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f'archive checksum mismatch: {path}')
    subprocess.run(['Rscript', '--vanilla', ROOT/'scripts/empirical.R'], cwd=folder, check=True)


def profile(binary, source):
    start = time.perf_counter()
    r = subprocess.run([binary, source, '--model', 'JC69', '--threads', '1'],
                       capture_output=True, check=True, text=True, timeout=600)
    elapsed = time.perf_counter() - start
    score = float(re.search('^lnL=(.*)$', r.stdout, re.M)[1])
    tree = Path(str(source)+'.phyrust.treefile')
    return elapsed, score, tree.read_text()


def benchmark(folder, name, reference):
    with tempfile.TemporaryDirectory() as work:
        source = Path(work)/'test.fa'
        shutil.copyfile(folder/(name+'.fa'), source)
        samples = [[], []]
        for repeat in range(3):
            fits = {}
            for i in ([0, 1] if repeat % 2 == 0 else [1, 0]):
                binary = [reference, ROOT/'bin/phyrust'][i]
                seconds, score, tree = profile(binary, source)
                samples[i].append(seconds)
                fits[i] = score, tree
            if abs(fits[0][0]-fits[1][0]) > 1e-6 or fits[0][1] != fits[1][1]:
                raise ValueError('scalar and accelerated fits differ')
        with source.open() as stream:
            names = {r.id for r in SeqIO.parse(stream, 'fasta')}
        treefile = Path(str(source)+'.phyrust.treefile')
        if {t.name for t in Phylo.read(treefile,'newick').get_terminals()} != names:
            raise ValueError('leaf names changed')
        subprocess.run([ROOT/'bin/iqtree2', '-s', source, '-te', treefile, '-blfix',
                        '-m', 'JC', '-T', '1', '-seed', '42', '--prefix', 'fixed'],
                       cwd=work, check=True, capture_output=True, timeout=300)
        report = (Path(work)/'fixed.iqtree').read_text()
        iq = float(re.search(r'Log-likelihood of the tree: ([-.0-9]+)', report)[1])
        if abs(score-iq) > 1e-4:
            raise ValueError(f'{name}: fixed tree lnL {score} vs {iq}')
        return dict(dataset=name, jc_lnL=score, iqtree=iq,
                    reference_s=round(statistics.median(samples[0]), 5),
                    accelerated_s=round(statistics.median(samples[1]), 5))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', type=Path, required=True)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--prepared', action='store_true')
    parser.add_argument('--benchmark-only', action='store_true')
    args = parser.parse_args()
    args.dir.mkdir(exist_ok=True, parents=True)
    if not args.prepared:
        prepare(args.dir)
    with (args.dir/'bench.csv').open('x') as out:
        for i, (name, spec) in enumerate(SOURCES.items()):
            source = args.dir/(name+'.fa')
            if hashlib.sha256(source.read_bytes().replace(b'\r\n',b'\n')).hexdigest() != spec[-1]:
                raise ValueError('converted FASTA checksum mismatch')
            row = benchmark(args.dir, name, args.reference)
            if i == 0:
                writer = csv.DictWriter(out, fieldnames=row, lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            if not args.benchmark_only:
                subprocess.run([ROOT/'bin/phyrust', source, '--model','AUTO-BIC',
                                '--starts','2','--search','SPR','--threads','8'], check=True)


if __name__ == '__main__':
    main()

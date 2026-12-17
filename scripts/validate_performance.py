"""Reproduce the 0.9 fixed-model panel and alternating binary benchmarks."""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import numpy as np
from Bio import Phylo, SeqIO
from panel7 import AA, rescore, splits

CASES = [('primates', 'WAG+F+G4'), ('chloroplast', 'LG+I+G4'), ('sim', 'POISSON+G4'),
         ('primates', 'LG+F+I+G4'), ('chloroplast', 'LG+F+I+G4'), ('sim', 'LG+G4')]


def timed(cmd, cost):
    with cost.with_suffix('.stdout').open('w') as stream:
        subprocess.run(['/usr/bin/time', '-f', '%e %M', '-o', cost, *cmd],
                       stdout=stream, stderr=subprocess.STDOUT, check=True)
    wall, rss = cost.read_text().split()
    return float(wall), int(rss)


def run_phy(exe, source, directory, key, model):
    directory.mkdir(exist_ok=True, parents=True)
    fa = directory / (key+'.fa')
    shutil.copyfile(source, fa)
    return timed([exe, fa, '--datatype', 'aa', '--model', model, '--threads', '4'],
                 directory / (key+'.cost'))


def run(args):
    for i, (name, model) in enumerate(CASES):
        source = args.data / (name+'.fa')
        key = name+'-'+model
        if i < 3:
            run_phy(args.baseline, source, args.work/'old', name, model)
        run_phy(args.fast, source, args.work/'new', key, model)
        prefix = args.work/'iq'/key
        prefix.parent.mkdir(exist_ok=True)
        timed([args.iq, '-s', source, '-st', 'AA', '-m', model, '-T', '4', '-seed', '42',
               '--prefix', prefix, '-redo'], prefix.with_suffix('.cost'))


def read_fit(directory, key):
    stem = str(directory/key)+'.fa.phyrust.'
    stats = dict(x.split('=', 1) for x in Path(stem+'stats').read_text().splitlines() if '=' in x)
    return stats, Phylo.read(stem+'treefile', 'newick')


def compare(args):
    truth = splits(Phylo.read(args.data/'truth.nwk', 'newick'))
    for i, (name, model) in enumerate(CASES):
        key = name+'-'+model
        source = args.data/(name+'.fa')
        rows = {r.id: np.array([AA.index(c) for c in str(r.seq)]) for r in SeqIO.parse(source, 'fasta')}
        assert (args.work/'new'/(key+'.fa')).read_bytes() == source.read_bytes()
        stats, tree = read_fit(args.work/'new', key)
        assert stats['model'] == model
        iq = args.work/'iq'/key
        report = iq.with_suffix('.iqtree').read_text()
        assert re.search(r'Model of substitution: (\S+)', report)[1] == model
        score = float(re.search(r'Log-likelihood of the tree: (\S+)', report)[1])
        other = Phylo.read(iq.with_suffix('.treefile'), 'newick')
        for t in (tree, other):
            assert sorted(x.name for x in t.get_terminals()) == sorted(rows)
        ll = float(stats['lnL'])
        residual = abs(float(rescore(tree, rows, model, stats, '')) - ll)
        assert residual < .001, (key, residual)
        result = dict(dataset=name, model=model, taxa=len(rows), sites=len(next(iter(rows.values()))),
                      phyrust=ll, iqtree=score, delta=round(ll-score, 7), rf=len(splits(tree)^splits(other)),
                      phy_truth=len(splits(tree)^truth) if name=='sim' else '',
                      iq_truth=len(splits(other)^truth) if name=='sim' else '',
                      scipy_abs=f'{residual:.3g}', sha256=hashlib.sha256(source.read_bytes()).hexdigest())
        if i < 3:
            assert (args.work/'old'/(name+'.fa')).read_bytes() == source.read_bytes()
            old, before = read_fit(args.work/'old', name)
            assert old['model']==model and splits(before)==splits(tree)
            assert abs(float(old['lnL'])-ll) <= 1e-6
        for label, stem in [('old', args.work/'old'/name if i<3 else None),
                            ('new', args.work/'new'/key), ('iq', iq)]:
            wall, rss = stem.with_suffix('.cost').read_text().split() if stem else ('','')
            result[label+'_s'], result[label+'_KiB'] = wall, rss
        yield result


def repeat(args):
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(args.repeats+1):
            order = [('old', args.baseline), ('new', args.fast)]
            if i%2:
                order.reverse()
            for label, exe in order:
                directory = Path(tmp)/label
                wall, rss = run_phy(exe, args.data/'primates.fa', directory, 'test', args.model)
                stats, tree = read_fit(directory, 'test')
                if i == 0 and label == 'old':
                    ref, topology = float(stats['lnL']), splits(tree)
                assert abs(float(stats['lnL'])-ref)<=1e-6 and splits(tree)==topology
                yield dict(iteration=i, binary=label, model=args.model, wall_s=wall, rss_KiB=rss,
                           lnL=stats['lnL'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['run', 'compare', 'repeat'])
    parser.add_argument('--work', type=Path, default=Path('build/perf09'))
    parser.add_argument('--data', type=Path, default=Path('build/panel7'))
    parser.add_argument('--fast', type=Path, default=Path('bin/phyrust'))
    parser.add_argument('--baseline', type=Path, default=Path('build/perf09/base'))
    parser.add_argument('--iq', type=Path, default=Path('bin/iqtree2'))
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--model', default='LG+F+I+G4')
    args = parser.parse_args()
    if args.action == 'run':
        run(args)
    else:
        import sys
        for index, row in enumerate((compare if args.action=='compare' else repeat)(args)):
            if not index:
                writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
            sys.stdout.flush()

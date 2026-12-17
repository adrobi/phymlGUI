"""Paired validation of fixed and adaptive protein SPR searches."""
import ast
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys

from check_newton_panel import check
from newton_panel import ROOT, simulate

ENGINES = {'old-spr': ('base', 1), 'adaptive-spr': ('new', 1), 'multi-spr': ('new', 3)}


def cases(root):
    for model in ('LG', 'WAG'):
        for name in ('globins45', 'lemurs', 'fn3', 'Pkinase'):
            yield root / f'{model}-{name}', model, name, None
    for i in range(500):
        model = 'LG' if i < 250 else 'WAG'
        seed = 730000 + i
        mask = ('random', 'block')[i % 2]
        yield root / f'{model}-{seed}-{mask}', model, mask, seed


def fit(case, engine):
    folder, model, scenario, seed = case
    root = folder.parent
    if engine == 'old-spr':
        if seed is None:
            folder.mkdir()
            shutil.copyfile(ROOT/'build/large'/f'{scenario}.fa', folder/'input.fa')
        else:
            simulate(root, model, seed, n=24, sites=96)
    binary, count = ENGINES[engine]
    out = folder/engine
    out.mkdir()
    shutil.copyfile(folder/'input.fa', out/'in.fa')
    with (out/'stdout').open('w') as stream:
        subprocess.run(['/usr/bin/time', '-f', '%e %M', '-o', 'cost', root/binary,
                        'in.fa', '--model', model+'+G4', '--datatype', 'aa', '--threads', '1',
                        '--search', 'SPR', '--starts', str(count)], cwd=out, check=True,
                       stdout=stream, stderr=subprocess.STDOUT)


def verify(case):
    folder, model, scenario, seed = case
    rows = list(check(folder, model, scenario, ENGINES, all_spr=True))
    for row in rows:
        path = folder / row['engine'] / 'in.fa.phyrust.stats'
        stats = dict(line.split('=', 1) for line in path.read_text().splitlines())
        scores = ast.literal_eval(stats['start_lnL'])
        if (len(scores) != ENGINES[row['engine']][1] or stats['model'] != model+'+G4'
                or abs(max(scores)-float(row['lnL'])) > 1e-6):
            raise ValueError(path)
        row.update(seed=seed, starts=len(scores), first_lnL=scores[0], start_lnL=stats['start_lnL'])
    if abs(rows[1]['first_lnL']-rows[2]['first_lnL']) > 1e-8:
        raise ValueError(folder)
    return rows


if __name__ == '__main__':
    root, mode, workers = sys.argv[1:]
    panel = list(cases(Path(root).resolve()))
    with ThreadPoolExecutor(int(workers)) as pool:
        if mode == 'check':
            rows = [r for batch in pool.map(verify, panel) for r in batch]
            if len({r['sha256'] for r in rows if r['seed']}) != 500:
                raise ValueError('duplicate alignment')
            writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        else:
            list(pool.map(lambda item: fit(item, mode), panel))

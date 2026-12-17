"""Re-run the same 508 inputs and verify each retained start."""
import ast
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys

from check_newton_panel import check
from spr500 import cases


def scores(out):
    stats = dict(x.split('=', 1) for x in (out/'in.fa.phyrust.stats').read_text().splitlines())
    return ast.literal_eval(stats['start_lnL'])


def fit(binary, source, out, starts, threads):
    out.mkdir()
    shutil.copyfile(source/'input.fa', out/'in.fa')
    with (out/'stdout').open('w') as stream:
        subprocess.run(['/usr/bin/time', '-f', '%e %M', '-o', 'cost', binary, 'in.fa',
                        '--model', source.name.split('-')[0]+'+G4', '--datatype', 'aa',
                        '--search', 'SPR', '--starts', str(starts), '--threads', str(threads)],
                       cwd=out, check=True, stdout=stream, stderr=subprocess.STDOUT)


def prepare(root, case):
    source, model, scenario, seed = case
    folder = root/source.name
    folder.mkdir()
    for path in ['input.fa','old-spr','multi-spr']:
        (folder/path).symlink_to(source/path)
    if seed:
        (folder/'truth.nwk').symlink_to(source/'truth.nwk')
        complete = source.name.rsplit('-',1)[0]+'-complete'
        (root/complete).symlink_to(source.parent/complete)
    fit(root/'new', source, folder/'guard-spr', 3, 1)


def verify(root, case):
    source, model, scenario, seed = case
    folder = root/source.name
    _, previous, row = check(folder,model,scenario,['old-spr','multi-spr','guard-spr'],all_spr=True)
    fixed = scores(folder/'old-spr')[0]
    old = scores(folder/'multi-spr')
    new = scores(folder/'guard-spr')
    if (len(new)!=3 or len(old)!=3 or abs(max(new)-float(row['lnL']))>1e-6
            or new[0]+1e-6<fixed or any(x+1e-6<y for x,y in zip(new,old))):
        raise ValueError((folder, fixed, old, new))
    row.update(seed=seed, fixed=fixed, previous=old, guarded=new,
               delta_lnL=max(new)-max(old), previous_RF=previous['RF_truth'])
    return row


if __name__ == '__main__':
    source, dest, mode, jobs = sys.argv[1:]
    root = Path(dest).resolve()
    panel = list(cases(Path(source).resolve()))
    with ThreadPoolExecutor(int(jobs)) as pool:
        if mode == 'run':
            list(pool.map(lambda case: prepare(root,case),panel))
        elif mode == 'check':
            rows = list(pool.map(lambda case: verify(root,case),panel))
            if len({r['sha256'] for r in rows if r['seed']})!=500:
                raise ValueError('incomplete panel')
            writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)

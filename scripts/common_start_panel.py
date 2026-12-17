"""Run one shared NJ start per alignment. Use a fresh output directory."""
import csv
from pathlib import Path
import shutil
import subprocess
import sys

from Bio import Phylo
from check_newton_panel import alignment, check
from check_scale import splits
from newton_panel import ROOT
from pool_panel import cases


def run(folder, name, args):
    out = folder / name
    out.mkdir()
    shutil.copyfile(folder / 'input.fa', out / 'in.fa')
    with (out / 'stdout').open('w') as stream:
        subprocess.run(['/usr/bin/time', '-f', '%e %M', '-o', 'cost', *args],
                       cwd=out, stdout=stream, stderr=subprocess.STDOUT, check=True)


def panel(source, dest, mode):
    for folder, mod, scenario in cases(dest, 'sim'):
        original = source / folder.name
        model = mod + '+G4'
        start = folder / 'start.nwk'
        if mode == 'prepare':
            folder.mkdir()
            for filename in ['input.fa', 'truth.nwk']:
                shutil.copyfile(original / filename, folder / filename)
            complete = original.with_name(original.name.rsplit('-', 1)[0] + '-complete')
            (dest / complete.name).symlink_to(complete, target_is_directory=True)
            for version in ['old', 'new']:
                tree = subprocess.check_output([dest / version, folder / 'input.fa',
                                                '--model', model, '--nj-only'])
                if version == 'old':
                    start.write_bytes(tree)
                elif tree != start.read_bytes():
                    raise ValueError(f'{folder}: NJ mismatch')
            run(folder, 'iq', [ROOT/'bin/iqtree2', '-s', 'in.fa', '-st', 'AA', '-m',
                model, '-T', '4', '-seed', '42', '-fast', '-keep-ident',
                '-t', start, '--prefix', 'result'])
            run(folder, 'rax', [ROOT/'bin/raxml-ng', '--fast', '--msa', 'in.fa',
                '--model', model, '--threads', '4', '--seed', '42', '--tree', start,
                '--prefix', 'result'])
        elif mode == 'fit':
            nj = subprocess.check_output([dest/'new', folder/'input.fa', '--model', model, '--nj-only'])
            if nj != start.read_bytes():
                raise ValueError(f'{folder}: new NJ mismatch')
            for version in ['old', 'new']:
                run(folder, version+'-spr', [dest/version, 'in.fa', '--datatype', 'aa',
                    '--model', model, '--threads', '4', '--search', 'SPR'])
        elif mode == 'check':
            labels = {key:i for i,key in enumerate(alignment(folder))}
            def signature(path):
                return splits(Phylo.read(path, 'newick'), labels)
            if (signature(start) != signature(folder/'rax/result.raxml.startTree')
                    or f'Reading input tree file {start}' not in (folder/'iq/stdout').read_text()
                    or (folder/'input.fa').read_bytes() != (original/'input.fa').read_bytes()):
                raise ValueError(f'{folder}: shared start or input mismatch')
            yield from check(folder, mod, scenario, ['old-spr','new-spr','iq','rax'], all_spr=True)
        else:
            raise ValueError(mode)


if __name__ == '__main__':
    source, dest, mode = sys.argv[1:]
    rows = list(panel(Path(source).resolve(), Path(dest).resolve(), mode))
    if mode == 'check':
        if len(rows) != 400 or len({r['sha256'] for r in rows}) != 100:
            raise ValueError('incomplete panel')
        writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

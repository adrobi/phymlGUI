"""Interleave fixed and adaptive search on a single logical CPU with taskset."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

from spr500 import cases


def measure(root):
    # First two seeds from each model/mask cell, in both execution orders.
    selected = [c for c in cases(root) if c[3] and c[3] % 250 < 4]
    with tempfile.TemporaryDirectory() as work:
        for folder, model, _, seed in selected:
            for repeat, order in enumerate([('base','new'), ('new','base')]):
                for binary in order:
                    path = Path(work)/'in.fa'
                    path.write_bytes((folder/'input.fa').read_bytes())
                    subprocess.run(['/usr/bin/time','-f','%U %S %e','-o','elapsed',
                                    root/binary,'in.fa','--model',model+'+G4','--datatype','aa',
                                    '--threads','1','--search','SPR'], cwd=work, check=True,
                                   stdout=subprocess.DEVNULL)
                    expected = 'old-spr' if binary == 'base' else 'adaptive-spr'
                    tree = 'in.fa.phyrust.treefile'
                    if (Path(work)/tree).read_bytes() != (folder/expected/tree).read_bytes():
                        raise ValueError((folder, binary))
                    user, system, wall = (Path(work)/'elapsed').read_text().split()
                    yield seed, repeat, binary, user, system, wall


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['seed','repeat','binary','user_s','system_s','wall_s'])
    writer.writerows(measure(Path(sys.argv[1]).resolve()))

"""Reproduce the original early-stop failures with four threads."""
import csv
from pathlib import Path
import sys
import tempfile

from guard_panel import cases, fit, scores


def regressions(source, root):
    with tempfile.TemporaryDirectory() as work:
        for folder, _, _, seed in cases(source):
            fixed = scores(folder/'old-spr')[0]
            prev = scores(folder/'multi-spr')[0]
            if prev + 1e-6 >= fixed:
                continue
            serial = root/folder.name/'guard-spr'
            for count in (1,3):
                out = Path(work)/f'{seed}-{count}'
                fit(root/'new', folder, out, count, 4)
                tree = 'in.fa.phyrust.treefile'
                if (scores(out) != scores(serial)[:count] or scores(out)[0]+1e-6 < fixed
                        or (count == 3 and (serial/tree).read_bytes()!=(out/tree).read_bytes())):
                    raise ValueError(folder)
                yield seed, count, fixed, prev, scores(out)[0], max(scores(out))


if __name__ == '__main__':
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['seed','starts','fixed','adaptive','guarded_first','guarded_best'])
    writer.writerows(regressions(*(Path(arg).resolve() for arg in sys.argv[1:])))

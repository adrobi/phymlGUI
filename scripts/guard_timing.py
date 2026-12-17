"""Interleave builds and check thread reproducibility on the SPR panel."""
import csv
from pathlib import Path
import sys
import tempfile

from guard_panel import cases, fit, scores


def benchmark(source, root):
    with tempfile.TemporaryDirectory() as work:
        for folder, _, _, seed in cases(source):
            if seed is None or seed%250>=2:
                continue
            reference = folder/'multi-spr'
            guarded = root/folder.name/'guard-spr'
            for repeat, order in enumerate([('old','new'), ('new','old')]):
                for binary in order:
                    out = Path(work)/f'{seed}-{repeat}-{binary}'
                    path = source/'new' if binary=='old' else root/'new'
                    fit(path,folder,out,3,4)
                    check = reference if binary=='old' else guarded
                    tree = 'in.fa.phyrust.treefile'
                    if (scores(out)!=scores(check)
                            or (out/tree).read_bytes()!=(check/tree).read_bytes()):
                        raise ValueError(out)
                    yield seed, binary, repeat, 3, 4, *(out/'cost').read_text().split()
            if seed==730000:
                for count, threads in [(3,1),(3,16),(16,1),(16,16)]:
                    result = None
                    for binary in ('old','new') if threads==1 and count==3 else ('new',):
                        out = Path(work)/f'{count}-{threads}-{binary}'
                        fit(source/'new' if binary=='old' else root/'new',folder,out,count,threads)
                        result = scores(out), (out/tree).read_bytes()
                        if threads==1:
                            serial = result
                        elif result!=serial:
                            raise ValueError('thread-dependent result')
                        yield seed, binary, 0, count, threads, *(out/'cost').read_text().split()


if __name__ == '__main__':
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['seed','build','repeat','starts','threads','seconds','peak_KiB'])
    writer.writerows(benchmark(*(Path(arg).resolve() for arg in sys.argv[1:])))

"""Generate independent replicates and run one command at a time."""
from pathlib import Path
import shutil
import sys
from memory_panel import ROOT, generate, run

REAL = {'chloroplast': 'panel7', 'primates': 'panel7', 'fn3': 'large', 'Pkinase': 'large'}
MODELS = ['LG', 'WAG']


def cases(series):
    for m in MODELS:
        if series == 'repeat':
            for rep in range(3):
                yield f'{m}-r{rep}', m, 128, 256, 160000 + rep
        elif series == 'short':
            for rep in range(3):
                yield f'{m}-s{rep}', m, 256, 96, 161000 + rep
        elif series == 'real':
            for name in REAL:
                yield f'{m}-{name}', m, 0, 0, name
        elif series == 'long':
            for n in [1000,2500,5000]:
                yield f'{m}-{n}', m, n, 1024, 160000+n
        else:
            raise ValueError(series)


if __name__ == '__main__':
    dest = Path(sys.argv[1]).resolve()
    for key, m, n, length, seed in cases(sys.argv[2]):
        folder = dest/key
        if not (folder/'input.fa').exists():
            if n:
                generate(folder, m, n, length, seed)
            else:
                folder.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(ROOT/'build'/REAL[seed]/(seed+'.fa'), folder/'input.fa')
        for engine in sys.argv[3:]:
            print(key, engine, flush=True)
            run(folder, m, engine)

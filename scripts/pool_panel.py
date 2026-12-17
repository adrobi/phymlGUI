"""One independent input per seed, balanced across models and masks."""
from pathlib import Path
import shutil
import sys
from newton_panel import simulate, ROOT, run

REAL = ['globins45', 'lemurs', 'fn3', 'Pkinase']


def cases(root, series, prepare=False):
    for model, offset in [('LG', 0), ('WAG', 50)]:
        if series == 'sim':
            for index in range(50):
                seed = 180000 + offset + index
                kind = ['random', 'block'][index % 2]
                folder = root/f'{model}-{seed}-{kind}'
                if prepare and not (folder/'input.fa').exists():
                    simulate(root, model, seed, n=24, sites=96)
                yield folder, model, kind
        elif series == 'scale':
            from memory_panel import generate
            for n, length in [(128,256),(256,96)]:
                folder = root/f'{model}-scale{n}'
                if prepare and not (folder/'input.fa').exists():
                    generate(folder, model, n, length, 181000+n)
                yield folder, model, 'scale'
        elif series == 'real':
            for name in REAL:
                folder = root/f'{model}-{name}'
                if prepare and not (folder/'input.fa').exists():
                    folder.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(ROOT/'build/large'/(name+'.fa'), folder/'input.fa')
                yield folder, model, name
        else:
            raise ValueError(series)


if __name__ == '__main__':
    dest, group, *engines = sys.argv[1:]
    for folder, mod, scenario in cases(Path(dest).resolve(), group, prepare=True):
        for program in engines:
            print(folder.name, program, flush=True)
            run(folder, mod, program, search='NNI' if program in ('iq','rax') else 'SPR')

"""Measure one complete branch sweep and sampled NNI on each long input."""
import json
import os
from pathlib import Path
import subprocess
import sys
from vector_panel import cases, ROOT
from memory_panel import generate


def test_binary():
    result = subprocess.run(['cargo', 'test', '--release', '--locked', '--no-run',
                             '--message-format=json'], cwd=ROOT/'phyrust',
                            stdout=subprocess.PIPE, text=True, check=True)
    for line in result.stdout.splitlines():
        obj = json.loads(line)
        if obj.get('executable') and obj['target']['name'] == 'phyrust':
            return obj['executable']
    raise RuntimeError('No PhyRust test executable')


if __name__ == '__main__':
    dest = Path(sys.argv[1]).resolve()
    exe = test_binary()
    for key, model, n, sites, seed in cases('long'):
        folder = dest/key
        if not (folder/'input.fa').exists():
            generate(folder, model, n, sites, seed)
        print(key, flush=True)
        env = dict(os.environ, PHYRUST_CASE=str(folder), PHYRUST_MODEL=model+'+G4',
                   RAYON_NUM_THREADS='4')
        with (folder/'sweep.log').open('w') as stream:
            subprocess.run(['/usr/bin/time','-f','%e %M','-o',folder/'sweep.cost',
                            exe,'--ignored','--exact','linked::long_protein_sweep'],
                           env=env, stdout=stream, stderr=subprocess.STDOUT, check=True)
        if '1 passed' not in (folder/'sweep.log').read_text():
            raise RuntimeError('Missing sweep result')

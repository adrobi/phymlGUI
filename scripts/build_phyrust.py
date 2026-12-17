"""Build the native PhyRust executable for the current host into bin/."""
import os
from pathlib import Path
import shutil
import tempfile
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def main():
    crate = ROOT / 'phyrust'
    target = crate / 'target'
    args = ['--release', '--locked', '--target-dir', str(target)]
    for action in ('test', 'build'):
        subprocess.run(['cargo', action, *args], cwd=crate, check=True)
    name = 'phyrust.exe' if os.name == 'nt' else 'phyrust'
    (ROOT / 'bin').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT / 'bin') as stage:
        binary = Path(stage) / name
        shutil.copy2(target / 'release' / name, binary)
        binary.replace(ROOT / 'bin' / name)


if __name__ == '__main__':
    main()

"""Instrument a disposable copy of a PhyRust crate; never edit the input."""
from pathlib import Path
import shutil
import sys


def instrument(source, dest):
    dest.mkdir()
    for name in ['Cargo.toml', 'Cargo.lock']:
        shutil.copyfile(source/name, dest/name)
    for name in ['src', 'matrices']:
        shutil.copytree(source/name, dest/name)
    linked = dest/'src/linked.rs'
    code = linked.read_text()
    names = ['project','normalize','terms','derivatives','eval','score','optimize','projection']
    for i, name in enumerate(names):
        start = code.index('{', code.index('fn '+name+'('))+1
        code = code[:start]+f'\nlet _clock=Timer({i},Instant::now());\n'+code[start:]
    code += '''
use std::sync::atomic::{AtomicU64,Ordering};
static NS:[AtomicU64;8]=[const{AtomicU64::new(0)};8];
static CALLS:[AtomicU64;8]=[const{AtomicU64::new(0)};8];
struct Timer(usize, Instant);
impl Drop for Timer {
    fn drop(&mut self) {
        NS[self.0].fetch_add(self.1.elapsed().as_nanos() as u64,Ordering::Relaxed);
        CALLS[self.0].fetch_add(1,Ordering::Relaxed);
    }
}
'''
    start = code.index('{',code.index('pub fn run(args:'))+1
    report = '''
struct Report;
impl Drop for Report {
    fn drop(&mut self) {
        for (i,name) in NAMES.iter().enumerate() {
            eprintln!("{} {} {}",name,CALLS[i].load(Ordering::Relaxed),NS[i].load(Ordering::Relaxed));
        }
    }
}
let _report=Report;
'''.replace('NAMES',str(names).replace("'", '"'))
    linked.write_text(code[:start]+report+code[start:])


if __name__ == '__main__':
    instrument(*(Path(x) for x in sys.argv[1:]))

"""Reproduce the PAML holdout protocol with released examples, fixed hashes and seeds."""
import csv
import hashlib
from pathlib import Path
import re
import subprocess
import sys
import urllib.request

from Bio import Phylo
from Bio.Seq import Seq
from validate_phyrust import splits

ROOT = Path(__file__).resolve().parents[1]
REV = '4c7902fe972737ef5e80bb18f159a6e6acace3d3'
DOCS = ROOT/'docs/validation/panel-060'


def load(work):
    data = {}
    for entry in (DOCS/'inputs.sha256').read_text().splitlines():
        digest, name = entry.split()
        path = work/name
        if not path.exists():
            rel = 'lysozyme/'+name if name.startswith('lysozyme') else name
            urllib.request.urlretrieve(f'https://raw.githubusercontent.com/abacus-gene/paml/{REV}/examples/{rel}', path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(name)
        lines = iter(s.strip() for s in path.read_text().splitlines() if s.strip())
        head = next(lines).split()
        n, sites = map(int, head[:2])
        rows = {}
        if head[2:] == ['I']:
            labels = [next(lines) for _ in range(n)]
            seqs = [''] * n
            for i, line in enumerate(s for s in lines if not s.isdigit()):
                seqs[i % n] += ''.join(line.split())
            for label, seq in zip(labels, seqs):
                if len(seq) != sites:
                    raise ValueError(name)
                rows[label] = ''.join(c if c != '.' else seqs[0][j] for j, c in enumerate(seq))
        else:
            for _ in range(n):
                label = re.sub(r'[^A-Za-z0-9_.-]', '_', next(lines))
                seq = ''
                while len(seq) < sites:
                    seq += ''.join(x for x in next(lines).split() if not x.isdigit())
                rows[label] = seq
        if len(rows) != n or any(len(s) != sites or '.' in s for s in rows.values()):
            raise ValueError(name)
        if name.startswith('lysozyme'):
            rows = {k: str(Seq(v).translate()) for k,v in rows.items()}
            if any('*' in s for s in rows.values()):
                raise ValueError('unexpected stop')
            name = 'lysozyme.aa'
        data[name] = rows
    return data


def write_fa(path, rows):
    path.write_text(''.join(f'>{k}\n{s}\n' for k,s in rows.items()))


def iq(source, model, tree=None):
    prefix = str(source)+('.fixed' if tree else '.search')
    args = ['-te', tree, '-blfix'] if tree else []
    cmd = [ROOT/'bin/iqtree2', '-s', source, '-m', 'JC' if model == 'JC69' else model,
           '-T', '1', '-seed', '42', '-redo', '--prefix', prefix, *args]
    with open(prefix+'.stdout','w') as stream:
        subprocess.run(cmd, check=True, stdout=stream, stderr=subprocess.STDOUT)
    report = Path(prefix+'.iqtree').read_text()
    value = float(re.search('Log-likelihood of the tree: ([-.0-9]+)',report)[1])
    return value, Phylo.read(prefix+'.treefile', 'newick')


def compare(work, name, rows, model, parts=None):
    run = work/(name+'-'+model)
    run.mkdir(exist_ok=True)
    source = run/'input.fa'
    write_fa(source, rows)
    cmd = [ROOT/'bin/phyrust', source, '--model', model, '--starts', '2', '--threads', '1']
    if parts:
        spec = run/'parts.txt'
        spec.write_text(parts)
        cmd.extend(['--partitions', spec])
    with (run/'run.log').open('w') as stream:
        subprocess.run(cmd, stdout=stream, check=True)
    tree = Path(str(source)+'.phyrust.treefile')
    t = Phylo.read(tree,'newick')
    stats = dict(x.split('=',1) for x in Path(str(source)+'.phyrust.stats').read_text().splitlines())
    value = float(stats['lnL'])
    if sorted(x.name for x in t.get_terminals()) != sorted(rows):
        raise ValueError(name)
    other = rf = norm = ''
    if parts:
        fixed = 0.
        for line in parts.splitlines():
            label, ranges = line.split('=')
            sub, key = [s.strip() for s in label.split(',')]
            indices = []
            for r in ranges.split(','):
                fields = [int(x) for x in re.findall(r'\d+', r)]
                indices.extend(range(fields[0]-1, fields[1], fields[2] if len(fields)>2 else 1))
            p = run/(key+'.fa')
            write_fa(p,{k: ''.join(v[j] for j in indices) for k,v in rows.items()})
            score,_ = iq(p,sub,tree)
            fixed += score
            yield dict(name=name+'.'+key,model=sub,lnL=stats['partition.'+key].split('\t')[2],
                       fixed=score,iq='',rf='',normalized_rf='')
    else:
        fixed,_ = iq(source,model,tree)
        other,u = iq(source,model)
        if sorted(x.name for x in u.get_terminals()) != sorted(rows):
            raise ValueError(name)
        rf = len(splits(t)^splits(u))
        norm = rf/(2*len(rows)-6)
    yield dict(name=name,model=model,lnL=value,fixed=fixed,iq=other,rf=rf,normalized_rf=norm)


def run(work):
    work.mkdir(parents=True,exist_ok=True)
    data = load(work)
    for name,rows in data.items():
        for model in (['POISSON','LG','WAG'] if name.endswith('.aa') else ['JC69']):
            yield from compare(work,name,rows,model)
    yield from compare(work,'abglobin.aa',data['abglobin.aa'],'PARTITIONED','LG, alpha = 1-141\nWAG, beta = 142-285')
    yield from compare(work,'abglobin.nuc',data['abglobin.nuc'],'PARTITIONED',
                       'JC69, pos12 = 1-855\\3, 2-855\\3\nF81, pos3 = 3-855\\3')


if __name__ == '__main__':
    out = csv.DictWriter(sys.stdout, fieldnames='name model lnL fixed iq rf normalized_rf'.split(),lineterminator='\n')
    out.writeheader()
    failed = []
    for row in run(Path(sys.argv[1]).resolve()):
        out.writerow(row)
        sys.stdout.flush()
        if not abs(float(row['lnL'])-row['fixed']) < .001:
            failed.append((row['name'],row['model']))
    if failed:
        raise ValueError(f'fixed length mismatch: {failed}')

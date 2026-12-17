"""Replay each AUTO candidate as an explicit PhyRust fit on the same input."""
import argparse
import math
from pathlib import Path
import subprocess
import tempfile


def replay(exe, source, datatype, starts, search, partitions=None):
    with tempfile.TemporaryDirectory() as tmp:
        fasta = Path(tmp) / 'data.fa'
        fasta.write_bytes(source.read_bytes())
        spec = Path(tmp) / 'sections.txt'
        lines = partitions.read_text(encoding='utf-8-sig').splitlines() if partitions else []

        def fit(model, sections):
            cmd = [exe, fasta, '--datatype', datatype, '--starts', str(starts),
                   '--search', search, '--model', model, '--threads', '1']
            if sections:
                spec.write_text('\n'.join(sections), encoding='utf8')
                cmd.extend(['--partitions', spec])
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
            rows = Path(str(fasta)+'.phyrust.stats').read_text().splitlines()
            return dict(row.split('=', 1) for row in rows), [
                row[10:].split('\t') for row in rows if row.startswith('candidate=')]

        stats, rows = fit('PARTITIONED' if lines else 'AUTO-BIC', lines)
        assert stats['selection_basis'] == 'full-search'
        assert len(rows) == 24 * (sum(line.strip().startswith('AUTO-') for line in lines) or 1)
        largest = 0.
        for label, score, count, aic, aicc, bic in rows:
            part, _, model = label.rpartition(':')
            sections = []
            for line in lines:
                if line.strip().startswith('AUTO-'):
                    rest = line.split(',', 1)[1]
                    name = rest.split('=', 1)[0].strip()
                    fixed = stats['partition.'+name].split('\t')[0]
                    line = (model if name == part else fixed) + ',' + rest
                sections.append(line)
            explicit, _ = fit('PARTITIONED' if sections else model, sections)
            largest = max(largest, abs(float(score)-float(explicit['lnL'])))
            assert largest < 1e-8, label
            assert explicit['k'] == count, label
            for key, value in [('AIC', aic), ('AICc', aicc), ('BIC', bic)]:
                if value:
                    assert math.isclose(float(explicit[key]), float(value), rel_tol=0, abs_tol=1e-8), label
                else:
                    assert key not in explicit
        print(source.name, len(rows), 'fits, max |delta lnL|', largest)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('source', type=Path)
    parser.add_argument('--datatype', choices=['aa', 'nt'], default='aa')
    parser.add_argument('--starts', type=int, default=2)
    parser.add_argument('--search', choices=['NNI', 'SPR'], default='NNI')
    parser.add_argument('--partitions', type=Path)
    replay(**vars(parser.parse_args()))

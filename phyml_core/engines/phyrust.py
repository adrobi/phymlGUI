"""Experimental DNA and protein PhyRust engine."""
import csv
import math
import os
from pathlib import Path

from ..launchers import Native
from ..utils import exe_name
from .base import Engine, EngineOutputs, Issue, param_text, positive_int


class PhyRust(Engine):
    key = 'phyrust'
    name = 'PhyRust'
    label_key = 'engine_phyrust'

    def models(self, datatype):
        if datatype == 'aa':
            return [base + freq + suffix for base in ('LG', 'WAG', 'POISSON', 'LGWAG')
                    for freq in ('', '+F') for suffix in ('', '+G4', '+I', '+I+G4')
                    ] + ['AUTO-BIC', 'AUTO-AIC', 'AUTO-AICc', 'PARTITIONED']
        if datatype != 'nt':
            return []
        return [base + suffix for base in ('JC69', 'K80', 'HKY85', 'GTR', 'F81', 'TN93')
                for suffix in ('', '+G4', '+I', '+I+G4')] + ['AUTO-BIC', 'AUTO-AIC', 'AUTO-AICc', 'PARTITIONED']

    def executable(self, params, paths):
        return paths.find_tool(params.get('phyrust_path', ''), (exe_name('phyrust'),))

    def validate(self, params, paths):
        issues = []
        exe = self.executable(params, paths)
        if not exe or not os.path.isfile(exe):
            issues.append(Issue('error', 'val_no_exe', (self.name, exe)))
        datatype = params.get('datatype', 'nt')
        model = param_text(params, 'model', 'JC69')
        if model not in self.models(datatype):
            issues.append(Issue('error', 'invalid_option', ('model',)))
        if model == 'PARTITIONED' and not os.path.isfile(param_text(params, 'phyrust_partitions')):
            issues.append(Issue('error', 'phyrust_missing_parts'))
        method = param_text(params, 'support_method', '0')
        if method not in ('bootstrap', '0'):
            issues.append(Issue('error', 'invalid_support'))
        search = param_text(params, 'phyrust_search', 'NNI')
        guided_ok = datatype == 'aa' and not model.startswith('AUTO-') and model != 'PARTITIONED'
        if search not in ('NNI', 'SPR') and not (search == 'GUIDED' and guided_ok):
            issues.append(Issue('error', 'invalid_option', ('phyrust_search',)))
        fields = [('mpi_np', '1', 1024), ('phyrust_starts', '1', 16)]
        if method == 'bootstrap':
            fields.append(('bootstrap_replicates', '100', 100000))
        for key, default, limit in fields:
            value = param_text(params, key, default)
            if len(value) > 10 or not positive_int(value) or int(value) > limit:
                issues.append(Issue('error', 'invalid_option', (key,)))
        return issues

    def normalize(self, params):
        return dict(params, use_mpi=False), []

    def launcher(self, params):
        return Native()

    def command(self, exe, phylip, params):
        search = param_text(params, 'phyrust_search', 'NNI')
        cmd = [exe, phylip, '--model', param_text(params, 'model', 'JC69'),
               '--threads', param_text(params, 'mpi_np', '1'),
               '--starts', param_text(params, 'phyrust_starts', '1'),
               '--search', 'SPR' if search == 'GUIDED' else search]
        if search == 'GUIDED':
            cmd.append('--guided')
        if params.get('datatype') == 'aa' or params.get('model') == 'PARTITIONED':
            cmd.extend(['--datatype', params.get('datatype', 'nt')])
        if params.get('model') == 'PARTITIONED':
            cmd.extend(['--partitions',
                        os.path.abspath(param_text(params, 'phyrust_partitions'))])
        if param_text(params, 'support_method') == 'bootstrap':
            cmd.extend(['--bootstrap', param_text(params, 'bootstrap_replicates', '100')])
        return cmd

    def outputs(self, phylip):
        prefix = phylip + '.phyrust.'
        return EngineOutputs(prefix + 'treefile', prefix + 'stats', prefix + 'boot', prefix + 'signals.tsv')

    def parse_stats(self, outputs):
        try:
            lines = Path(outputs.stats).read_text(encoding='utf8').splitlines()
        except (OSError, UnicodeError):
            return {}
        stats = dict(line.split('=', 1) for line in lines if '=' in line and not line.startswith('candidate='))
        rows = []
        for line in lines:
            if not line.startswith('candidate='):
                continue
            fields = line.partition('=')[2].split('\t')
            if len(fields) != 6:
                continue
            try:
                row = dict(model=fields[0], lnL=float(fields[1]), k=int(fields[2]))
                for key, value in zip(('AIC', 'AICc', 'BIC'), fields[3:]):
                    if value:
                        row[key] = float(value)
                rows.append(row)
            except ValueError:
                continue
        groups = {}
        for row in rows:
            groups.setdefault(row['model'].rpartition(':')[0], []).append(row)
        for group in groups.values():
            for key in ('AIC', 'AICc', 'BIC'):
                valid = [r for r in group if key in r]
                if not valid:
                    continue
                best = min(r[key] for r in valid)
                for r in valid:
                    r['d'+key] = r[key] - best
                    r['w'+key] = math.exp(-0.5 * r['d'+key])
                total = sum(r['w'+key] for r in valid)
                for r in valid:
                    r['w'+key] /= total
        if rows:
            stats['models'] = rows

        # Older binaries do not write a concordance report.
        try:
            with open(outputs.log, encoding='utf8', newline='') as stream:
                signals = []
                for row in csv.DictReader(stream, delimiter='\t', quoting=csv.QUOTE_NONE):
                    for key in ('edge', 'used', 'sampled', 'decisive'):
                        row[key] = int(row[key])
                    for key in ('sCF', 'sDF1', 'sDF2'):
                        row[key] = '—' if row[key] == 'NA' else float(row[key])
                    signals.append(row)
                stats['signals'] = signals
        except (OSError, ValueError, KeyError, TypeError, csv.Error):
            pass
        return stats

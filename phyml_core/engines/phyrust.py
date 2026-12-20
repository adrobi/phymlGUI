"""DNA and protein PhyRust engine."""
import csv
import math
import os
from pathlib import Path

from ..launchers import Native
from ..utils import exe_name
from .base import Engine, EngineOutputs, Issue, param_text, positive_int

_RATE_SUFFIXES = ('', '+G4', '+I', '+I+G4', '+R2', '+R3', '+R4', '+I+R2', '+I+R3', '+I+R4')
_UNREST_SUFFIXES = ('', '+G4', '+I', '+I+G4')
_AA_BASES = ('LG', 'WAG', 'POISSON', 'LGWAG', 'JTT', 'VT', 'MTREV', 'CPREV', 'Q.PFAM', 'CUSTOM')
_NT_BASES = ('JC69', 'K80', 'F81', 'HKY85', 'K81', 'K81UF', 'TN93', 'TIM2', 'TIM3', 'TVM', 'SYM', 'GTR')
_NT_EMP_BASES = ('F81', 'HKY85', 'K81UF', 'TN93', 'TIM2', 'TIM3', 'TVM', 'GTR')


class PhyRust(Engine):
    key = 'phyrust'
    name = 'PhyRust'
    label_key = 'engine_phyrust'

    def models(self, datatype):
        auto = ['AUTO-FULL', 'AUTO-FULL-AIC', 'AUTO-FULL-AICc',
                'AUTO-BIC', 'AUTO-AIC', 'AUTO-AICc', 'PARTITIONED']
        if datatype == 'aa':
            standard = [base + freq + suffix for base in _AA_BASES
                        for freq in (('', '+F') if base == 'LGWAG' else ('', '+F', '+FO'))
                        for suffix in _RATE_SUFFIXES]
            mixtures = [base + mix + opt_w + suffix + pmsf for base in _AA_BASES if base != 'LGWAG'
                        for mix in ('+C10', '+C20', '+C60')
                        for opt_w in ('', '+W') for suffix in _RATE_SUFFIXES
                        for pmsf in ('', '+PMSF')]
            return standard + mixtures + auto
        if datatype != 'nt':
            return []
        standard = [base + freq + suffix for base in _NT_BASES
                    for freq in (('', '+FO') if base in _NT_EMP_BASES else ('',))
                    for suffix in _RATE_SUFFIXES]
        unrest = ['UNREST' + suffix for suffix in _UNREST_SUFFIXES]
        return standard + unrest + auto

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
        if model.split('+', 1)[0] == 'CUSTOM' and not os.path.isfile(param_text(params, 'phyrust_matrix')):
            issues.append(Issue('error', 'phyrust_missing_matrix'))
        tree_file = param_text(params, 'phyrust_tree')
        if params.get('phyrust_evaluate') and not os.path.isfile(tree_file):
            issues.append(Issue('error', 'phyrust_missing_tree'))
        elif tree_file and not os.path.isfile(tree_file):
            issues.append(Issue('error', 'phyrust_missing_tree'))
        test_trees = param_text(params, 'phyrust_test_trees')
        if test_trees and not os.path.isfile(test_trees):
            issues.append(Issue('error', 'phyrust_missing_tree'))
        seed_text = param_text(params, 'phyrust_seed')
        if seed_text and (len(seed_text) > 18 or not seed_text.isdigit()):
            issues.append(Issue('error', 'invalid_option', ('phyrust_seed',)))
        method = param_text(params, 'support_method', '0')
        if method not in ('bootstrap', 'tbe', 'ufb', 'sh-alrt', 'sh-alrt+ufb', 'abayes', '0'):
            issues.append(Issue('error', 'invalid_support'))
        elif model.startswith('UNREST') and method in ('tbe', 'ufb', 'sh-alrt', 'sh-alrt+ufb', 'abayes'):
            issues.append(Issue('error', 'invalid_support'))
        search = param_text(params, 'phyrust_search', 'NNI')
        guided_ok = datatype == 'aa' and not model.startswith('AUTO-') and model != 'PARTITIONED'
        if search not in ('NNI', 'SPR') and not (search == 'GUIDED' and guided_ok):
            issues.append(Issue('error', 'invalid_option', ('phyrust_search',)))
        fields = [('mpi_np', '1', 1024), ('phyrust_starts', '1', 16)]
        if method in ('bootstrap', 'tbe', 'ufb', 'sh-alrt+ufb'):
            fields.append(('bootstrap_replicates', '1000' if method in ('ufb', 'sh-alrt+ufb') else '100', 100000))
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
        if (params.get('datatype') == 'aa'
                or params.get('model') == 'PARTITIONED'
                or param_text(params, 'model', '').startswith('AUTO-FULL')):
            cmd.extend(['--datatype', params.get('datatype', 'nt')])
        if params.get('model') == 'PARTITIONED':
            cmd.extend(['--partitions',
                        os.path.abspath(param_text(params, 'phyrust_partitions'))])
            if params.get('phyrust_proportional'):
                cmd.append('--proportional')
            if params.get('phyrust_merge'):
                cmd.append('--merge-partitions')
            if params.get('phyrust_gcf'):
                cmd.append('--gcf')
        if params.get('phyrust_scfl'):
            cmd.append('--scfl')
        if params.get('phyrust_asr'):
            cmd.append('--asr')
        if param_text(params, 'model', '').split('+', 1)[0] == 'CUSTOM':
            mat_path = param_text(params, 'phyrust_matrix')
            if mat_path:
                cmd.extend(['--matrix', os.path.abspath(mat_path)])
        seed_text = param_text(params, 'phyrust_seed')
        if seed_text:
            cmd.extend(['--seed', seed_text])
        tree_file = param_text(params, 'phyrust_tree')
        if tree_file:
            cmd.extend(['--tree', os.path.abspath(tree_file)])
            if params.get('phyrust_evaluate'):
                cmd.append('--evaluate')
        test_trees = param_text(params, 'phyrust_test_trees')
        if test_trees:
            cmd.extend(['--test-trees', os.path.abspath(test_trees)])
        method = param_text(params, 'support_method', '0')
        if method == 'bootstrap':
            cmd.extend(['--bootstrap', param_text(params, 'bootstrap_replicates', '100')])
        elif method == 'tbe':
            cmd.extend(['--support', 'tbe',
                        '--bootstrap', param_text(params, 'bootstrap_replicates', '100')])
        elif method in ('ufb', 'sh-alrt+ufb'):
            cmd.extend(['--support', method,
                        '--bootstrap', param_text(params, 'bootstrap_replicates', '1000')])
        elif method in ('sh-alrt', 'abayes'):
            cmd.extend(['--support', method])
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

        # Older binaries or --no-signals runs do not write a concordance report.
        try:
            with open(outputs.log, encoding='utf8', newline='') as stream:
                signals = []
                for row in csv.DictReader(stream, delimiter='\t', quoting=csv.QUOTE_NONE):
                    for key in ('edge', 'used', 'sampled', 'decisive'):
                        row[key] = int(row[key])
                    if 'gN' in row:
                        row['gN'] = int(row['gN'])
                    for key in ('sCF', 'sDF1', 'sDF2', 'sCF_L', 'sDF1_L', 'sDF2_L',
                                'gCF', 'gDF1', 'gDF2', 'gDFP'):
                        if key in row:
                            row[key] = '—' if row[key] == 'NA' else float(row[key])
                    signals.append(row)
                stats['signals'] = signals
        except (OSError, ValueError, KeyError, TypeError, csv.Error):
            pass

        prefix = outputs.stats[:-len('stats')] if outputs.stats.endswith('stats') else ''
        if prefix:
            for suffix, stat_key, ints, floats in (
                ('composition.tsv', 'composition', ('sites', 'df'), ('chi2', 'p_value')),
                ('tests.tsv', 'topology_tests', ('rank',), ('lnL', 'deltaL', 'p_KH', 'p_SH', 'p_AU', 'c_ELW')),
                ('roots.tsv', 'roots', ('edge',), ('lnL', 'deltaL', 'root_prob', 'position')),
            ):
                try:
                    with open(prefix + suffix, encoding='utf8', newline='') as stream:
                        parsed_rows = []
                        for row in csv.DictReader(stream, delimiter='\t', quoting=csv.QUOTE_NONE):
                            for key in ints:
                                if key in row:
                                    row[key] = int(row[key])
                            for key in floats:
                                if key in row:
                                    row[key] = float(row[key])
                            parsed_rows.append(row)
                        if parsed_rows:
                            stats[stat_key] = parsed_rows
                except (OSError, ValueError, KeyError, TypeError, csv.Error):
                    pass
        return stats

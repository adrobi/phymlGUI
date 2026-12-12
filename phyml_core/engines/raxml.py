"""RAxML-NG 2.x single-alignment searches."""
import os
import re
from pathlib import Path

from ..launchers import Native
from ..utils import exe_name
from .base import Engine, EngineOutputs, Issue, param_text, positive_int


class Raxml(Engine):
    key = 'raxml'
    name = 'RAxML-NG'
    label_key = 'engine_raxml'

    def models(self, datatype):
        if datatype == 'nt':
            return ['GTR+G', 'GTR+I+G', 'GTR+F+G', 'GTR', 'HKY+G', 'HKY+I+G', 'HKY',
                    'TN93+G', 'K80+G', 'K80', 'JC+G', 'JC']
        return ['LG+G', 'LG+F+G', 'LG+I+G', 'WAG+G', 'WAG+F+G', 'JTT+G', 'JTT+F+G',
                'DAYHOFF+G', 'BLOSUM62+G', 'MTREV+G', 'MTMAM+G']

    def executable(self, params, paths):
        return paths.find_tool(params.get('raxml_path', ''), (exe_name('raxml-ng'),))

    def validate(self, params, paths):
        issues = []
        exe = self.executable(params, paths)
        if not exe or not os.path.isfile(exe):
            issues.append(Issue('error', 'val_no_exe', (self.name, exe)))
        method = param_text(params, 'support_method', 'bootstrap')
        if method not in ('bootstrap', '0'):
            issues.append(Issue('error', 'invalid_support'))
        fields = [('mpi_np', '2')]
        if param_text(params, 'raxml_seed'):
            fields.append(('raxml_seed', ''))
        for key, choices in [('raxml_start', ('auto', 'pars', 'rand')),
                             ('raxml_metric', ('fbp', 'tbe')),
                             ('raxml_search', ('adaptive', 'classic'))]:
            if param_text(params, key, choices[0]) not in choices:
                issues.append(Issue('error', 'invalid_option', (key,)))
        if params.get('raxml_start', 'auto') != 'auto':
            fields.append(('raxml_count', '1'))
        if method == 'bootstrap':
            fields.append(('bootstrap_replicates', '100'))
        for key, default in fields:
            value = param_text(params, key, default)
            if not positive_int(value):
                issues.append(Issue('error', 'val_not_number', (key, value)))
        return issues

    def normalize(self, params):
        return dict(params, use_mpi=False), []

    def launcher(self, params):
        return Native()

    def command(self, exe, phylip, params):
        boot = param_text(params, 'support_method', 'bootstrap') == 'bootstrap'
        model = self.models(params.get('datatype', 'nt'))[0]
        cmd = [exe, '--all' if boot else '--search', '--msa', phylip,
               '--prefix', phylip, '--model', param_text(params, 'model', model),
               '--threads', param_text(params, 'mpi_np', '2')]
        if param_text(params, 'raxml_seed'):
            cmd.extend(['--seed', param_text(params, 'raxml_seed')])
        start = param_text(params, 'raxml_start', 'auto')
        if start != 'auto':
            cmd.extend(['--tree', start + '{' + param_text(params, 'raxml_count', '1') + '}'])
        cmd.extend(['--opt-topology', param_text(params, 'raxml_search', 'adaptive')])
        if boot:
            cmd.extend(['--bs-metric', param_text(params, 'raxml_metric', 'fbp')])
            cmd.extend(['--bs-trees', param_text(params, 'bootstrap_replicates', '100')])
        return cmd

    def outputs(self, phylip):
        prefix = phylip + '.raxml.'
        return EngineOutputs(prefix + 'bestTree', prefix + 'log', prefix + 'bootstraps', prefix + 'log')

    def parse_stats(self, outputs):
        try:
            text = Path(outputs.stats).read_text(encoding='utf8', errors='replace')
        except OSError:
            return {}
        fields = {'model': r'Model: (\S+)', 'taxa': r'Loaded alignment with (\d+) taxa',
                  'lnL': r'Final LogLikelihood: ([-.\d]+)', 'time': r'Elapsed time: ([.\d]+ seconds)',
                  'k': r'Free parameters .*?: (\d+)', 'gamma': r'alpha: ([.\d]+)'}
        for key in ('AIC', 'AICc', 'BIC'):
            fields[key] = key + r' score: ([-.\d]+)'
        return {key: m[1] for key, pattern in fields.items() if (m := re.search(pattern, text))}

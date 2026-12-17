"""Verify matching inputs, trees, likelihoods and the SPR cache ablation."""
import csv
from pathlib import Path
import sys
from pool_panel import cases
from check_newton_panel import check


def results(root, group):
    seen = set()
    for folder, model, scenario in cases(root, group):
        rows = list(check(folder, model, scenario,
                          ['old-spr','cache-spr','new-spr','iq','rax'], all_spr=True))
        before, cached, pooled = rows[:3]
        identity = before['sha256'] if group == 'sim' else (model, before['sha256'])
        if identity in seen:
            raise ValueError(f'{folder}: duplicated input')
        seen.add(identity)
        if cached['RF_old'] or abs(float(cached['lnL'])-float(before['lnL']))>1e-6:
            raise ValueError(f'{folder}: SPR ranking changed')
        if float(pooled['lnL'])+1e-6<float(cached['lnL']):
            raise ValueError(f'{folder}: incumbent was lost')
        yield from rows
    if group == 'sim' and len(seen)!=100:
        raise ValueError('incomplete simulation panel')


if __name__ == '__main__':
    data = list(results(Path(sys.argv[1]),sys.argv[2]))
    writer = csv.DictWriter(sys.stdout, fieldnames=data[0], lineterminator='\n')
    writer.writeheader()
    writer.writerows(data)

"""Paired inference over inputs, resampling independently within each cell."""
import csv
import sys
import numpy as np
from scipy.stats import binomtest


def summarize(path):
    panel = {}
    with open(path) as stream:
        for r in csv.DictReader(stream):
            if r['seed']:
                key = r['model'], r['scenario'], int(r['seed'])
                panel.setdefault(key, {})[r['engine']] = r
    keys = sorted(panel)
    cells = sorted(set(k[:2] for k in keys))
    if len(cells) != 4 or any(sum(k[:2] == c for k in keys) != 125 for c in cells):
        raise ValueError('incomplete panel')
    print(cells)

    def column(engine, field):
        return np.array([float(panel[k][engine][field]) for k in keys])

    rng = np.random.default_rng(730500)
    draws = rng.integers(125, size=(20000,4,125), dtype=np.int32)
    draws += 125*np.arange(4, dtype=np.int32)[None,:,None]
    engines = ['old-spr','adaptive-spr','multi-spr']
    for engine in engines:
        rf = column(engine, 'RF_truth')
        print(engine, 'RF', rf.sum(), rf.mean(), rf.reshape(4,125).sum(axis=1),
              'alpha MAE', np.mean(abs(column(engine,'alpha')-.6)))
    p_values = []
    for i, j in [(1,0),(2,1),(2,0)]:
        a, b = engines[i], engines[j]
        rf = column(a,'RF_truth') - column(b,'RF_truth')
        ll = column(a,'lnL') - column(b,'lnL')
        lower, higher = int(sum(rf<0)), int(sum(rf>0))
        p_values.append(binomtest(lower,lower+higher).pvalue if lower+higher else 1.)
        ci = np.percentile(rf[draws].mean(axis=(1,2)),[2.5,97.5])
        print(a,b,'RF',lower,sum(rf==0),higher,rf.mean(),ci,
              'lnL',sum(ll>1e-6),sum(ll< -1e-6),ll.mean(),ll.min(),ll.max())
    order = np.argsort(p_values)
    adjusted = np.empty(3)
    adjusted[order] = np.minimum(1,np.maximum.accumulate(np.sort(p_values)*[3,2,1]))
    print('Holm-adjusted sign test p:', adjusted)


if __name__ == '__main__':
    summarize(sys.argv[1])

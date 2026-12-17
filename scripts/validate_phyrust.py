"""Simulate independent DNA alignments and rescore exported trees with SciPy.

Run with OPENBLAS_NUM_THREADS=1. Requires NumPy, SciPy and Biopython.
Synthetic JC69, mean rate one, equal branch lengths except the suppressed root.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from Bio import Phylo
from Bio.Phylo.Newick import Clade, Tree
from scipy.linalg import expm
from scipy.special import gammainc, gammaincinv, logsumexp


def classes(alpha, pinv):
    if alpha:
        cuts = gammaincinv(alpha, np.arange(5) / 4)
        rates = 4 * np.diff(gammainc(alpha + 1, cuts))
    else:
        rates = [1.]
    result = [(r / (1 - pinv), (1 - pinv) / len(rates)) for r in rates]
    if pinv:
        result.append((0., pinv))
    return result


def simulate(n, sites, seed, alpha, pinv, length):
    rng = np.random.default_rng(seed)
    rates, weights = zip(*classes(alpha, pinv))
    rate = rng.choice(rates, sites, p=weights)
    rows = {}

    def evolve(start, count, parent):
        probability = -np.expm1(-4 * rate * length / 3)
        seq = np.where(rng.random(sites) < probability, rng.integers(4, size=sites), parent)
        node = Clade(branch_length=length)
        if count == 1:
            node.name = f'T{start:04d}'
            rows[node.name] = seq
        else:
            half = count // 2
            node.clades = [evolve(start, half, seq), evolve(start+half, count-half, seq)]
        return node

    tree = Tree(root=evolve(0, n, rng.integers(4, size=sites)))
    return rows, tree


def splits(tree):
    names = {t.name for t in tree.get_terminals()}
    anchor = min(names)
    result = set()
    for node in tree.get_nonterminals():
        side = {t.name for t in node.get_terminals()}
        if 1 < len(side) < len(names)-1:
            result.add(frozenset(side if anchor in side else names-side))
    return result


def rescore(rows, tree, stats, tip_states=None):
    """No pattern compression. Use matrix exponentials and sitewise log sums."""
    pi = np.array(json.loads(stats['frequencies']))
    q = np.zeros((4, 4))
    q[np.triu_indices(4, 1)] = json.loads(stats['rates'])
    q = (q + q.T) * pi
    np.fill_diagonal(q, -q.sum(axis=1))
    q /= -pi @ q.diagonal()

    def likelihood(node, rate):
        if node.is_terminal():
            return (np.eye(4) if tip_states is None else tip_states)[rows[node.name]], 0.
        values, scale = 1., 0.
        for child in node.clades:
            part, offset = likelihood(child, rate)
            values = values * (part @ expm(q * rate * child.branch_length).T)
            scale = scale + offset
        norm = values.sum(axis=1)
        norm[norm == 0] = 1
        return values / norm[:, None], scale + np.log(norm)

    logs = []
    for rate, weight in classes(float(stats.get('gamma', 0)), float(stats.get('pinv', 0))):
        values, offset = likelihood(tree.root, rate)
        with np.errstate(divide='ignore'):
            logs.append(np.log(values @ pi) + offset + math.log(weight))
    return logsumexp(logs, axis=0).sum()


def run(work, exe, n, sites, seed, model, alpha, pinv, length, threads):
    rows, truth = simulate(n, sites, seed, alpha, pinv, length)
    path = work / 'data.fa'
    path.write_text(''.join(f'>{k}\n' + np.array(list('ACGT'), dtype='S1')[v].tobytes().decode() + '\n'
                            for k, v in rows.items()))
    start = time.perf_counter()
    result = subprocess.run([exe, path, '--model', model, '--threads', str(threads)],
                            capture_output=True, text=True, check=True, timeout=1800)
    seconds = time.perf_counter() - start
    stats = dict(line.split('=', 1) for line in result.stdout.splitlines() if '=' in line)
    tree = Phylo.read(str(path) + '.phyrust.treefile', 'newick')
    assert sorted(t.name for t in tree.get_terminals()) == sorted(rows)
    assert all(0 <= c.branch_length <= 10.00001 for c in tree.find_clades() if c != tree.root)
    with open(str(path) + '.phyrust.signals.tsv') as handle:
        signals = list(csv.DictReader(handle, delimiter='\t'))
    assert len(signals) == n - 3
    for row in signals:
        if int(row['used']):
            assert abs(sum(float(row[k]) for k in ('sCF', 'sDF1', 'sDF2')) - 100) < .00002
        else:
            assert row['sCF'] == 'NA'
    delta = abs(rescore(rows, tree, stats) - float(stats['lnL']))
    rf = len(splits(tree) ^ splits(truth))
    assert math.isfinite(delta) and delta < 1e-4, delta
    return dict(n=n, sites=sites, seed=seed, model=model, alpha_true=alpha, pinv_true=pinv,
                branch=length, threads=threads, seconds=round(seconds, 3), lnL=stats['lnL'],
                abs_delta=f'{delta:.4g}', RF=rf, max_RF=2*(n-3),
                alpha=stats.get('gamma',''), pinv=stats.get('pinv',''))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', type=Path, default=Path('bin/phyrust'))
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--output', type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--large', action='store_true')
    mode.add_argument('--stress', action='store_true')
    parser.add_argument('--only-seed', type=int)
    args = parser.parse_args()
    cases = [(16, 1000, 101, base + suffix, .7, .2, .04)
             for base in ('JC69','K80','HKY85','GTR') for suffix in ('', '+I', '+G4', '+I+G4')]
    if args.large:
        cases = [(n, sites, seed, model, alpha, pinv, length)
                 for n, sites, model, alpha, pinv, length in [
                     (32, 3000, 'JC69+I+G4', .7, .2, .04),
                     (64, 5000, 'JC69+G4', .4, 0, .01),
                     (128, 10000, 'JC69', 0, 0, .03)]
                 for seed in (101, 202, 303)]
    if args.stress:
        cases = [(32, 1500, seed, model, .35, .3, .001)
                 for seed in (101, 202, 303) for model in ('JC69', 'JC69+I+G4')]
    if args.only_seed is not None:
        cases = [case for case in cases if case[2] == args.only_seed]
        if not cases:
            parser.error('seed is not in this suite')
    with tempfile.TemporaryDirectory() as temp, args.output.open('x', newline='') as out:
        writer = None
        for case in cases:
            row = run(Path(temp), args.exe.resolve(), *case, args.threads)
            if writer is None:
                writer = csv.DictWriter(out, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            print(row, flush=True)

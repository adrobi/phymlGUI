#!/usr/bin/env python3
"""Reproducible head-to-head benchmark: PhyRust vs IQ-TREE 2 vs RAxML-NG vs PhyML.

Runs:
  1. Real empirical datasets (DNA & AA) — wall time, topology lnL (on a unified
     IQ-TREE 2 evaluator), and normalized Robinson-Foulds distance.
  2. Ground-truth simulations (DNA GTR+G4, AA LG+G4, and site-heterogeneous C20
     Long-Branch Attraction) — exact RF distance to the true tree.
  3. Outgroup-free ML rooting under non-reversible UNREST+G4 (PhyRust vs IQ-TREE 2
     12.12+G4; RAxML-NG does not support non-reversible DNA models).
  4. Fast branch support + diagnostics throughput (aBayes, SH-aLRT, sCF/sCF_L,
     composition chi-square, multi-start RELL topology tests).

Outputs JSON + Markdown tables to the specified output directory.
"""
from __future__ import annotations

import argparse
import io
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
from Bio import Phylo
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "bin"
PHYRUST = str(BIN / "phyrust")
IQTREE = str(BIN / "iqtree2")
RAXML = str(BIN / "raxml-ng")
PHYML = str(BIN / "phyml")

AA_ALPHABET = "ARNDCQEGHILKMFPSTWYV"
DNA_ALPHABET = "ACGT"


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name, chunks = None, []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(chunks)))
            name = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line.replace(" ", ""))
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def write_phylip(records: list[tuple[str, str]], path: Path) -> None:
    n = len(records)
    length = len(records[0][1])
    with path.open("w", encoding="utf-8") as fh:
        fh.write(f"{n} {length}\n")
        for name, seq in records:
            fh.write(f"{name} {seq}\n")


def unrooted_splits(newick_text: str) -> tuple[frozenset[str], set[frozenset[str]]]:
    tree = Phylo.read(io.StringIO(newick_text), "newick")
    all_taxa = frozenset(t.name for t in tree.get_terminals())
    splits: set[frozenset[str]] = set()
    for clade in tree.get_nonterminals():
        leaves = frozenset(t.name for t in clade.get_terminals())
        if 1 < len(leaves) < len(all_taxa) - 1:
            comp = all_taxa - leaves
            splits.add(min(leaves, comp, key=lambda s: (len(s), sorted(s))))
    return all_taxa, splits


def normalized_rf(nwk_a: str, nwk_b: str) -> float:
    taxa_a, sa = unrooted_splits(nwk_a)
    taxa_b, sb = unrooted_splits(nwk_b)
    assert taxa_a == taxa_b, f"taxon mismatch: {taxa_a ^ taxa_b}"
    n = len(taxa_a)
    max_splits = n - 3
    if max_splits <= 0:
        return 0.0
    return len(sa ^ sb) / (2.0 * max_splits)


def root_split(newick_text: str) -> frozenset[str]:
    tree = Phylo.read(io.StringIO(newick_text), "newick")
    all_taxa = frozenset(t.name for t in tree.get_terminals())
    if len(tree.root.clades) != 2:
        return frozenset()
    left = frozenset(t.name for t in tree.root.clades[0].get_terminals())
    right = all_taxa - left
    return min(left, right, key=lambda s: (len(s), sorted(s)))


def timed_run(cmd: list[str], cwd: Path | None = None, timeout: float | None = None) -> tuple[float, subprocess.CompletedProcess]:
    t0 = time.perf_counter()
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    dt = time.perf_counter() - t0
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{res.stdout}\n{res.stderr}")
    return dt, res


def parse_iqtree_lnl(iqtree_file: Path) -> float:
    text = iqtree_file.read_text(encoding="utf-8")
    m = re.search(r"Log-likelihood of the tree:\s*([-0-9.]+)", text)
    if not m:
        raise ValueError(f"lnL not found in {iqtree_file}")
    return float(m.group(1))


def parse_raxml_lnl(log_file: Path) -> float:
    text = log_file.read_text(encoding="utf-8")
    matches = re.findall(r"Final LogLikelihood:\s*([-0-9.]+)", text)
    if not matches:
        raise ValueError(f"Final LogLikelihood not found in {log_file}")
    return float(matches[-1])


def parse_phyrust_lnl(stats_file: Path) -> float:
    for line in stats_file.read_text(encoding="utf-8").splitlines():
        if line.startswith("lnL="):
            return float(line.split("=", 1)[1])
    raise ValueError(f"lnL not found in {stats_file}")


def parse_phyml_lnl(stats_file: Path) -> float:
    text = stats_file.read_text(encoding="utf-8")
    m = re.search(r"Log-likelihood:\s*([-0-9.]+)", text)
    if not m:
        raise ValueError(f"Log-likelihood not found in {stats_file}")
    return float(m.group(1))


def iqtree_eval_topology(aln: Path, tree_file: Path, iq_model: str, work: Path, tag: str, threads: int) -> float:
    """Evaluate a fixed topology on a unified IQ-TREE 2 scale (optimizing branch lengths & model params)."""
    pre = work / f"eval_{tag}"
    timed_run([
        IQTREE, "-s", str(aln), "-m", iq_model, "-te", str(tree_file),
        "-nt", str(threads), "-pre", str(pre), "-redo", "-quiet",
    ])
    return parse_iqtree_lnl(Path(str(pre) + ".iqtree"))


def run_phyrust(aln: Path, model: str, datatype: str, search: str, starts: int, threads: int,
                work: Path, tag: str, extra: list[str] | None = None) -> dict:
    dst = work / f"pr_{tag}.fa"
    shutil.copy(aln, dst)
    cmd = [
        PHYRUST, str(dst), "--datatype", datatype, "--model", model,
        "--search", search, "--starts", str(starts), "--threads", str(threads),
    ]
    if extra:
        cmd.extend(extra)
    dt, _ = timed_run(cmd)
    tree_path = Path(str(dst) + ".phyrust.treefile")
    stats_path = Path(str(dst) + ".phyrust.stats")
    return dict(
        time=dt,
        own_lnl=parse_phyrust_lnl(stats_path),
        tree=tree_path.read_text(encoding="utf-8").strip(),
        tree_path=tree_path,
        stats_path=stats_path,
    )


def run_iqtree(aln: Path, iq_model: str, threads: int, work: Path, tag: str,
               extra: list[str] | None = None) -> dict:
    pre = work / f"iq_{tag}"
    cmd = [
        IQTREE, "-s", str(aln), "-m", iq_model, "-nt", str(threads),
        "-pre", str(pre), "-redo", "-quiet", "-seed", "42",
    ]
    if extra:
        cmd.extend(extra)
    dt, _ = timed_run(cmd)
    tree_path = Path(str(pre) + ".treefile")
    iq_path = Path(str(pre) + ".iqtree")
    return dict(
        time=dt,
        own_lnl=parse_iqtree_lnl(iq_path),
        tree=tree_path.read_text(encoding="utf-8").strip(),
        tree_path=tree_path,
    )


def run_raxml(aln: Path, rx_model: str, starts: int, threads: int, work: Path, tag: str,
              extra: list[str] | None = None, timeout: float | None = None) -> dict | None:
    pre = work / f"rx_{tag}"
    cmd = [
        RAXML, "--msa", str(aln), "--model", rx_model,
        "--tree", f"pars{{{starts}}}",
        "--threads", str(threads), "--seed", "42", "--prefix", str(pre), "--redo",
    ]
    if extra:
        cmd.extend(extra)
    try:
        dt, _ = timed_run(cmd, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None
    tree_path = Path(str(pre) + ".raxml.bestTree")
    log_path = Path(str(pre) + ".raxml.log")
    return dict(
        time=dt,
        own_lnl=parse_raxml_lnl(log_path),
        tree=tree_path.read_text(encoding="utf-8").strip(),
        tree_path=tree_path,
    )


def run_phyml(aln: Path, datatype: str, model: str, work: Path, tag: str) -> dict:
    phy = work / f"pm_{tag}.phy"
    write_phylip(read_fasta(aln), phy)
    cmd = [PHYML, "-i", str(phy), "-d", datatype, "-m", model, "-b", "0", "-c", "4", "-a", "e", "--quiet"]
    dt, _ = timed_run(cmd)
    tree_path = Path(str(phy) + "_phyml_tree.txt")
    stats_path = Path(str(phy) + "_phyml_stats.txt")
    return dict(
        time=dt,
        own_lnl=parse_phyml_lnl(stats_path),
        tree=tree_path.read_text(encoding="utf-8").strip(),
        tree_path=tree_path,
    )


# ---------------------------------------------------------------------------
# Section 1: Real empirical datasets
# ---------------------------------------------------------------------------
def bench_real_datasets(threads: int, work: Path) -> list[dict]:
    cases = [
        dict(
            name="woodmouse (15×965 nt)",
            path=ROOT / "build/empirical/woodmouse.fa",
            datatype="nt",
            model_label="GTR+G4",
            pr_model="GTR+G4", pr_search="SPR", pr_starts=2,
            iq_model="GTR+G4",
            rx_model="GTR+G4", rx_starts=2,
            pm_model="GTR",
        ),
        dict(
            name="yeast (8×127k nt)",
            path=ROOT / "build/empirical/yeast.fa",
            datatype="nt",
            model_label="GTR+I+G4",
            pr_model="GTR+I+G4", pr_search="NNI", pr_starts=1,
            iq_model="GTR+I+G4",
            rx_model="GTR+I+G4", rx_starts=1,
            pm_model=None,
        ),
        dict(
            name="primates mtDNA (7×3331 AA)",
            path=ROOT / "build/vector/LG-primates/input.fa",
            datatype="aa",
            model_label="MTREV+R3",
            pr_model="MTREV+R3", pr_search="NNI", pr_starts=1,
            iq_model="mtREV+R3",
            rx_model="mtREV+R3", rx_starts=1,
            pm_model=None,
        ),
        dict(
            name="chloroplast (19×5144 AA)",
            path=ROOT / "build/vector/LG-chloroplast/input.fa",
            datatype="aa",
            model_label="CPREV+G4",
            pr_model="CPREV+G4", pr_search="SPR", pr_starts=2,
            iq_model="cpREV+G4",
            rx_model="cpREV+G4", rx_starts=2,
            pm_model="cpREV",
        ),
        dict(
            name="chloroplast C20 (19×5144 AA)",
            path=ROOT / "build/vector/LG-chloroplast/input.fa",
            datatype="aa",
            model_label="CPREV+C20+G4 (NNI)",
            pr_model="CPREV+C20+G4", pr_search="NNI", pr_starts=1,
            iq_model="cpREV+C20",
            rx_model=None, rx_starts=0,  # RAxML-NG has no built-in C20 profile mixture
            pm_model=None,
            iq_fast=True,
        ),
        dict(
            name="Pkinase (38×419 AA)",
            path=ROOT / "build/vector/LG-Pkinase/input.fa",
            datatype="aa",
            model_label="LG+G4",
            pr_model="LG+G4", pr_search="SPR", pr_starts=2,
            iq_model="LG+G4",
            rx_model="LG+G4", rx_starts=2,
            pm_model="LG",
        ),
        dict(
            name="fn3 (98×117 AA)",
            path=ROOT / "build/vector/LG-fn3/input.fa",
            datatype="aa",
            model_label="LG+G4",
            pr_model="LG+G4", pr_search="SPR", pr_starts=2,
            iq_model="LG+G4",
            rx_model="LG+G4", rx_starts=2,
            pm_model=None,
        ),
        dict(
            name="sim-100 (100×500 AA)",
            path=ROOT / "build/perf09/old/sim.fa",
            datatype="aa",
            model_label="LG+G4",
            pr_model="LG+G4", pr_search="SPR", pr_starts=2,
            iq_model="LG+G4",
            rx_model="LG+G4", rx_starts=2,
            pm_model=None,
        ),
        dict(
            name="large-1000 (1000×1024 AA)",
            path=ROOT / "build/vector/LG-1000/input.fa",
            datatype="aa",
            model_label="LG+G4 (NNI)",
            pr_model="LG+G4", pr_search="NNI", pr_starts=1,
            iq_model="LG+G4",
            rx_model="LG+G4", rx_starts=1,
            pm_model=None,
            iq_fast=True,
        ),
    ]

    results = []
    for idx, c in enumerate(cases):
        if not c["path"].exists():
            continue
        print(f"[Real {idx+1}/{len(cases)}] {c['name']} · {c['model_label']} ...", flush=True)
        row = dict(dataset=c["name"], model=c["model_label"], engines={})

        # IQ-TREE 2
        iq_extra = ["-fast"] if c.get("iq_fast") else None
        iq = run_iqtree(c["path"], c["iq_model"], threads, work, f"r{idx}", extra=iq_extra)
        row["engines"]["iqtree2"] = dict(time=iq["time"], own_lnl=iq["own_lnl"], eval_lnl=iq["own_lnl"], rf_vs_iq=0.0)

        # PhyRust (explicitly pass --no-signals for apples-to-apples pure ML search timing)
        pr = run_phyrust(c["path"], c["pr_model"], c["datatype"], c["pr_search"], c["pr_starts"],
                         threads, work, f"r{idx}", extra=["--no-signals"])
        pr_rf = normalized_rf(pr["tree"], iq["tree"])
        pr_eval = iq["own_lnl"] if pr_rf == 0.0 else iqtree_eval_topology(
            c["path"], pr["tree_path"], c["iq_model"], work, f"r{idx}_pr", threads)
        row["engines"]["phyrust"] = dict(time=pr["time"], own_lnl=pr["own_lnl"], eval_lnl=pr_eval, rf_vs_iq=pr_rf)

        # RAxML-NG
        if c["rx_model"] is not None:
            rx_extra = ["--search1"] if c.get("iq_fast") else None
            rx = run_raxml(c["path"], c["rx_model"], c["rx_starts"], threads, work, f"r{idx}",
                           extra=rx_extra, timeout=180.0 if c.get("iq_fast") else None)
            if rx is not None:
                rx_rf = normalized_rf(rx["tree"], iq["tree"])
                rx_eval = iq["own_lnl"] if rx_rf == 0.0 else iqtree_eval_topology(
                    c["path"], rx["tree_path"], c["iq_model"], work, f"r{idx}_rx", threads)
                row["engines"]["raxml_ng"] = dict(time=rx["time"], own_lnl=rx["own_lnl"], eval_lnl=rx_eval, rf_vs_iq=rx_rf)

        # PhyML (1-thread baseline where practical)
        if c["pm_model"] is not None:
            pm = run_phyml(c["path"], c["datatype"], c["pm_model"], work, f"r{idx}")
            pm_rf = normalized_rf(pm["tree"], iq["tree"])
            pm_eval = iq["own_lnl"] if pm_rf == 0.0 else iqtree_eval_topology(
                c["path"], pm["tree_path"], c["iq_model"], work, f"r{idx}_pm", threads)
            row["engines"]["phyml_1t"] = dict(time=pm["time"], own_lnl=pm["own_lnl"], eval_lnl=pm_eval, rf_vs_iq=pm_rf)

        rx_s = f" | RX={row['engines']['raxml_ng']['time']:.2f}s" if 'raxml_ng' in row['engines'] else ""
        pm_s = f" | PM1T={row['engines']['phyml_1t']['time']:.2f}s" if 'phyml_1t' in row['engines'] else ""
        print(f"   -> PR={pr['time']:.2f}s | IQ={iq['time']:.2f}s{rx_s}{pm_s} | RF={pr_rf:.3f} | dLnL={pr_eval - iq['own_lnl']:+.2f}", flush=True)
        results.append(row)
    return results


# ---------------------------------------------------------------------------
# Simulation utilities (ground truth trees, C20 LBA, non-reversible UNREST)
# ---------------------------------------------------------------------------
def load_lg() -> tuple[np.ndarray, np.ndarray]:
    nums = [float(x) for x in (ROOT / "phyrust/matrices/lg.dat").read_text().split()[:210]]
    S_flat, pi = nums[:190], np.array(nums[190:])
    S = np.zeros((20, 20))
    k = 0
    for i in range(1, 20):
        for j in range(i):
            S[i, j] = S[j, i] = S_flat[k]
            k += 1
    return S, pi / pi.sum()


def load_c20() -> list[tuple[float, np.ndarray]]:
    out = []
    for line in (ROOT / "phyrust/matrices/c20.dat").read_text().splitlines():
        vals = [float(x) for x in line.split()]
        if vals:
            w = vals[0]
            p = np.array(vals[1:])
            out.append((w, p / p.sum()))
    wsum = sum(w for w, _ in out)
    return [(w / wsum, p) for w, p in out]


def make_reversible_q(S: np.ndarray, pi: np.ndarray) -> np.ndarray:
    Q = S * pi[None, :]
    np.fill_diagonal(Q, -Q.sum(axis=1))
    return Q / (-np.dot(pi, np.diag(Q)))


def random_rooted_tree(n_taxa: int, rng: np.random.Generator, bl_low=0.03, bl_high=0.25):
    """Build a random binary rooted tree as nested tuples (left, len_l, right, len_r) or str."""
    nodes: list = [f"T{i:02d}" for i in range(n_taxa)]
    while len(nodes) > 1:
        i, j = rng.choice(len(nodes), size=2, replace=False)
        if i > j:
            i, j = j, i
        b = nodes.pop(j)
        a = nodes.pop(i)
        la = float(rng.uniform(bl_low, bl_high))
        lb = float(rng.uniform(bl_low, bl_high))
        nodes.append((a, la, b, lb))
    return nodes[0]


def tree_to_newick(node) -> str:
    def rec(x):
        if isinstance(x, str):
            return x
        a, la, b, lb = x
        return f"({rec(a)}:{la:.6f},{rec(b)}:{lb:.6f})"
    return rec(node) + ";"


def simulate_alignment(tree, n_sites: int, alphabet: str, components: list[tuple[float, np.ndarray, np.ndarray]],
                       rng: np.random.Generator, site_rates: np.ndarray | None = None) -> list[tuple[str, str]]:
    """Simulate sequences along a rooted tree under a mixture of (weight, pi, Q_norm) components."""
    k = len(alphabet)
    weights = np.array([c[0] for c in components], dtype=float)
    weights /= weights.sum()
    comp_ids = rng.choice(len(components), size=n_sites, p=weights)
    if site_rates is None:
        site_rates = np.ones(n_sites, dtype=float)

    # Sample root states per component.
    root_states = np.zeros(n_sites, dtype=np.int32)
    for ci, (_, pi, _) in enumerate(components):
        mask = comp_ids == ci
        cnt = int(mask.sum())
        if cnt:
            root_states[mask] = rng.choice(k, size=cnt, p=pi)

    seqs: dict[str, np.ndarray] = {}

    def descend(node, states):
        if isinstance(node, str):
            seqs[node] = states
            return
        a, la, b, lb = node
        for child, bl in ((a, la), (b, lb)):
            child_states = np.empty_like(states)
            # Group by component and rate bin (here discrete rate classes or 1.0)
            for ci, (_, _, Q) in enumerate(components):
                cmask = comp_ids == ci
                if not np.any(cmask):
                    continue
                unique_rates = np.unique(site_rates[cmask])
                for r in unique_rates:
                    rmask = cmask & (site_rates == r)
                    idxs = np.where(rmask)[0]
                    P = expm(Q * (bl * r))
                    P = np.maximum(P, 0.0)
                    P /= P.sum(axis=1, keepdims=True)
                    cdf = np.cumsum(P, axis=1)
                    u = rng.random(len(idxs))
                    parent_s = states[idxs]
                    child_states[idxs] = (u[:, None] > cdf[parent_s]).sum(axis=1).clip(0, k - 1)
            descend(child, child_states)

    descend(tree, root_states)
    return [(name, "".join(alphabet[s] for s in seqs[name])) for name in sorted(seqs)]


def discrete_gamma_rates(alpha: float, n_sites: int, rng: np.random.Generator) -> np.ndarray:
    from scipy.stats import gamma as sp_gamma
    bounds = [0.0] + [sp_gamma.ppf(i / 4.0, alpha, scale=1.0 / alpha) for i in (1, 2, 3)] + [np.inf]
    means = []
    for lo, hi in zip(bounds[:-1], bounds[1:]):
        hi_c = 1.0 if math.isinf(hi) else sp_gamma.cdf(hi, alpha + 1.0, scale=1.0 / alpha)
        lo_c = 0.0 if lo == 0.0 else sp_gamma.cdf(lo, alpha + 1.0, scale=1.0 / alpha)
        means.append(4.0 * (hi_c - lo_c))
    return rng.choice(means, size=n_sites)


def write_fasta(records: list[tuple[str, str]], path: Path) -> None:
    path.write_text("".join(f">{n}\n{s}\n" for n, s in records), encoding="utf-8")


# ---------------------------------------------------------------------------
# Section 2: Ground-truth simulations (DNA GTR+G4, AA LG+G4, AA C20 LBA)
# ---------------------------------------------------------------------------
def bench_ground_truth(threads: int, work: Path, n_reps: int = 8) -> dict:
    rng = np.random.default_rng(202603)
    out: dict = {}

    # 2a. DNA GTR+G4 (24 taxa x 1000 nt)
    print(f"[Sim DNA GTR+G4] {n_reps} replicates (24 taxa × 1000 nt) ...", flush=True)
    gtr_rates = np.array([1.1, 4.2, 0.8, 1.3, 4.6, 1.0])
    S_dna = np.zeros((4, 4))
    k = 0
    for i in range(4):
        for j in range(i + 1, 4):
            S_dna[i, j] = S_dna[j, i] = gtr_rates[k]
            k += 1
    pi_dna = np.array([0.30, 0.20, 0.22, 0.28])
    Q_dna = make_reversible_q(S_dna, pi_dna)

    dna_rows = []
    for r in range(n_reps):
        tree = random_rooted_tree(24, rng, 0.02, 0.20)
        true_nwk = tree_to_newick(tree)
        rates = discrete_gamma_rates(0.8, 1000, rng)
        aln = work / f"sim_dna_{r}.fa"
        write_fasta(simulate_alignment(tree, 1000, DNA_ALPHABET, [(1.0, pi_dna, Q_dna)], rng, rates), aln)
        pr = run_phyrust(aln, "GTR+G4", "nt", "SPR", 2, threads, work, f"sdna_{r}", extra=["--no-signals"])
        iq = run_iqtree(aln, "GTR+G4", threads, work, f"sdna_{r}")
        rx = run_raxml(aln, "GTR+G4", 2, threads, work, f"sdna_{r}")
        dna_rows.append(dict(
            pr_rf=normalized_rf(pr["tree"], true_nwk), pr_t=pr["time"],
            iq_rf=normalized_rf(iq["tree"], true_nwk), iq_t=iq["time"],
            rx_rf=normalized_rf(rx["tree"], true_nwk), rx_t=rx["time"],
        ))
    out["dna_gtr_g4"] = dna_rows

    # 2b. AA LG+G4 (24 taxa x 500 AA)
    print(f"[Sim AA LG+G4] {n_reps} replicates (24 taxa × 500 AA) ...", flush=True)
    S_lg, pi_lg = load_lg()
    Q_lg = make_reversible_q(S_lg, pi_lg)
    aa_rows = []
    for r in range(n_reps):
        tree = random_rooted_tree(24, rng, 0.03, 0.25)
        true_nwk = tree_to_newick(tree)
        rates = discrete_gamma_rates(0.9, 500, rng)
        aln = work / f"sim_aa_{r}.fa"
        write_fasta(simulate_alignment(tree, 500, AA_ALPHABET, [(1.0, pi_lg, Q_lg)], rng, rates), aln)
        pr = run_phyrust(aln, "LG+G4", "aa", "SPR", 2, threads, work, f"saa_{r}", extra=["--no-signals"])
        iq = run_iqtree(aln, "LG+G4", threads, work, f"saa_{r}")
        rx = run_raxml(aln, "LG+G4", 2, threads, work, f"saa_{r}")
        aa_rows.append(dict(
            pr_rf=normalized_rf(pr["tree"], true_nwk), pr_t=pr["time"],
            iq_rf=normalized_rf(iq["tree"], true_nwk), iq_t=iq["time"],
            rx_rf=normalized_rf(rx["tree"], true_nwk), rx_t=rx["time"],
        ))
    out["aa_lg_g4"] = aa_rows

    # 2c. Classic Felsenstein-zone Long-Branch Attraction under site-heterogeneous LG+C20+G4!
    # 8 taxa: two distant clades with long branches (0.95) separated by short internal edge (0.04).
    print("[Sim AA C20 LBA] 6 replicates (8-taxon Felsenstein zone × 1000 AA under LG+C20+G4) ...", flush=True)
    c20_profs = load_c20()
    c20_comps = [(w, p, make_reversible_q(S_lg, p)) for w, p in c20_profs]
    lba_tree = (
        (("L1", 1.15, ("S1a", 0.06, "S1b", 0.06), 0.05), 0.03, ("S2a", 0.06, "S2b", 0.06), 0.05),
        0.04,
        ("L2", 1.15, "S3", 0.06),
        0.04,
    )
    lba_nwk = tree_to_newick(lba_tree)
    lba_rows = []
    for r in range(6):
        rates = discrete_gamma_rates(0.7, 1000, rng)
        aln = work / f"sim_lba_{r}.fa"
        write_fasta(simulate_alignment(lba_tree, 1000, AA_ALPHABET, c20_comps, rng, rates), aln)
        pr_lg = run_phyrust(aln, "LG+G4", "aa", "SPR", 1, threads, work, f"lba_prlg_{r}", extra=["--no-signals"])
        pr_c20 = run_phyrust(aln, "LG+C20+G4", "aa", "SPR", 1, threads, work, f"lba_prc20_{r}", extra=["--no-signals"])
        rx_lg = run_raxml(aln, "LG+G4", 1, threads, work, f"lba_rx_{r}")
        iq_c20 = run_iqtree(aln, "LG+C20", threads, work, f"lba_iqc20_{r}")
        lba_rows.append(dict(
            pr_lg_rf=normalized_rf(pr_lg["tree"], lba_nwk),
            rx_lg_rf=normalized_rf(rx_lg["tree"], lba_nwk),
            pr_c20_rf=normalized_rf(pr_c20["tree"], lba_nwk), pr_c20_t=pr_c20["time"],
            iq_c20_rf=normalized_rf(iq_c20["tree"], lba_nwk), iq_c20_t=iq_c20["time"],
        ))
    out["aa_c20_lba"] = lba_rows
    return out


# ---------------------------------------------------------------------------
# Section 3: Outgroup-free ML rooting under non-reversible UNREST+G4
# ---------------------------------------------------------------------------
def bench_unrest_rooting(threads: int, work: Path, n_reps: int = 8) -> list[dict]:
    print(f"[Sim UNREST+G4 Rooting] {n_reps} replicates (12 taxa × 3000 nt) ...", flush=True)
    rng = np.random.default_rng(994411)
    # Strongly non-reversible DNA matrix (asymmetric transitions/transversions)
    pairs = [(0, 1), (0, 2), (0, 3), (1, 0), (1, 2), (1, 3),
             (2, 0), (2, 1), (2, 3), (3, 0), (3, 1), (3, 2)]
    raw = [0.4, 7.5, 0.5, 2.2, 0.6, 8.0, 1.8, 0.5, 0.7, 0.4, 1.5, 1.0]
    Q = np.zeros((4, 4))
    for r, (i, j) in zip(raw, pairs):
        Q[i, j] = r
    for i in range(4):
        Q[i, i] = -Q[i].sum()
    A = Q.T.copy()
    A[3, :] = 1.0
    pi = np.linalg.solve(A, np.array([0.0, 0.0, 0.0, 1.0]))
    Q_norm = Q / (-np.dot(pi, np.diag(Q)))

    rows = []
    for r in range(n_reps):
        tree = random_rooted_tree(12, rng, 0.06, 0.25)
        true_nwk = tree_to_newick(tree)
        true_root = root_split(true_nwk)
        rates = discrete_gamma_rates(1.0, 3000, rng)
        aln = work / f"sim_unrest_{r}.fa"
        write_fasta(simulate_alignment(tree, 3000, DNA_ALPHABET, [(1.0, pi, Q_norm)], rng, rates), aln)

        pr = run_phyrust(aln, "UNREST+G4", "nt", "NNI", 1, threads, work, f"unr_{r}", extra=["--no-signals"])
        pr_root = root_split(pr["tree"])
        pr_rf = normalized_rf(pr["tree"], true_nwk)
        pr_stats = dict(line.split("=", 1) for line in pr["stats_path"].read_text().splitlines() if "=" in line)
        pr_prob = float(pr_stats.get("root_prob", "0"))

        iq = run_iqtree(aln, "12.12+G4", threads, work, f"unr_{r}")
        iq_root = root_split(iq["tree"])
        iq_rf = normalized_rf(iq["tree"], true_nwk)
        rows.append(dict(
            pr_exact_root=int(pr_root == true_root),
            pr_root_prob=pr_prob,
            pr_rf=pr_rf,
            pr_t=pr["time"],
            iq_exact_root=int(iq_root == true_root),
            iq_rf=iq_rf,
            iq_t=iq["time"],
        ))
    return rows


# ---------------------------------------------------------------------------
# Section 4: Branch support + built-in diagnostics throughput
# ---------------------------------------------------------------------------
def bench_support_and_diagnostics(threads: int, work: Path) -> list[dict]:
    print("[Support & Diagnostics] chloroplast (19×5144 AA, CPREV+G4) & Pkinase (38×419 AA, LG+G4) ...", flush=True)
    rows = []
    for name, path, pr_m, iq_m, rx_m in [
        ("chloroplast (19×5144 AA)", ROOT / "build/vector/LG-chloroplast/input.fa", "CPREV+G4", "cpREV+G4", "cpREV+G4"),
        ("Pkinase (38×419 AA)", ROOT / "build/vector/LG-Pkinase/input.fa", "LG+G4", "LG+G4", "LG+G4"),
    ]:
        if not path.exists():
            continue
        pr_abayes = run_phyrust(path, pr_m, "aa", "SPR", 2, threads, work, f"sup_ab_{name[:4]}",
                                extra=["--support", "abayes", "--scfl"])
        pr_shalrt = run_phyrust(path, pr_m, "aa", "SPR", 2, threads, work, f"sup_sh_{name[:4]}",
                                extra=["--support", "sh-alrt"])
        # IQ-TREE 2 requires a second pass for --scf after ML search.
        iq_alrt = run_iqtree(path, iq_m, threads, work, f"sup_iq_{name[:4]}",
                             extra=["-alrt", "1000", "-abayes"])
        iq_scf_t, _ = timed_run([
            IQTREE, "-s", str(path), "-t", str(iq_alrt["tree_path"]),
            "--scf", "100", "-nt", str(threads),
            "-pre", str(work / f"sup_iqscf_{name[:4]}"), "-redo", "-quiet",
        ])
        rx_tbe = run_raxml(path, rx_m, 2, threads, work, f"sup_rx_{name[:4]}",
                           extra=["--all", "--bs-trees", "100", "--bs-metric", "tbe"])
        rows.append(dict(
            dataset=name,
            pr_abayes_scfl_comp_tests_t=pr_abayes["time"],
            pr_shalrt_t=pr_shalrt["time"],
            iq_alrt_abayes_scf_t=iq_alrt["time"] + iq_scf_t,
            rx_100tbe_t=rx_tbe["time"],
        ))
    return rows


def render_markdown(data: dict) -> str:
    lines: list[str] = []
    lines.append("# PhyRust Head-to-Head Benchmark Report")
    lines.append("")
    lines.append(f"- **Threads**: {data['threads']} (PhyML 3.3 is single-threaded)")
    lines.append("- **Engines**: PhyRust 0.18.0 (Phase 3), IQ-TREE 2.4.0, RAxML-NG 2.0.3, PhyML 3.3")
    lines.append("- **Unified topology score (`ΔlnL`)**: all output topologies re-evaluated by IQ-TREE 2 under the identical model (`0.0` = identical topology/score; `> 0` = better topology than IQ-TREE 2 default search).")
    lines.append("")

    lines.append("## 1. Real Empirical Datasets (Speed & Topology Accuracy)")
    lines.append("")
    lines.append("| Dataset | Model | PhyRust time | IQ-TREE 2 time | RAxML-NG time | PhyML (1T) | Speedup vs IQ-TREE | Speedup vs RAxML | RF(PR, IQ) | ΔlnL(PR − IQ) |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in data["real"]:
        e = r["engines"]
        pr = e["phyrust"]
        iq = e["iqtree2"]
        rx = e.get("raxml_ng")
        pm = e.get("phyml_1t")
        sp_iq = iq["time"] / pr["time"]
        sp_rx = f"{rx['time'] / pr['time']:.2f}×" if rx else "n/a"
        rx_t = f"{rx['time']:.2f}s" if rx else "—"
        pm_t = f"{pm['time']:.2f}s" if pm else "—"
        d_lnl = pr["eval_lnl"] - iq["eval_lnl"]
        lines.append(
            f"| {r['dataset']} | `{r['model']}` | {pr['time']:.2f}s | {iq['time']:.2f}s | {rx_t} | {pm_t} "
            f"| **{sp_iq:.2f}×** | {sp_rx} | {pr['rf_vs_iq']:.3f} | {d_lnl:+.2f} |"
        )
    lines.append("")

    lines.append("## 2. Ground-Truth Simulations (True Tree Recovery)")
    lines.append("")
    gt = data["ground_truth"]
    dna = gt["dna_gtr_g4"]
    aa = gt["aa_lg_g4"]
    lba = gt["aa_c20_lba"]
    lines.append("| Simulation Suite | PhyRust mean RF (time) | IQ-TREE 2 mean RF (time) | RAxML-NG mean RF (time) |")
    lines.append("|---|---:|---:|---:|")
    lines.append(
        f"| DNA `GTR+G4` (8× 24 taxa, 1000 nt) | "
        f"{np.mean([x['pr_rf'] for x in dna]):.4f} ({np.mean([x['pr_t'] for x in dna]):.2f}s) | "
        f"{np.mean([x['iq_rf'] for x in dna]):.4f} ({np.mean([x['iq_t'] for x in dna]):.2f}s) | "
        f"{np.mean([x['rx_rf'] for x in dna]):.4f} ({np.mean([x['rx_t'] for x in dna]):.2f}s) |"
    )
    lines.append(
        f"| AA `LG+G4` (8× 24 taxa, 500 AA) | "
        f"{np.mean([x['pr_rf'] for x in aa]):.4f} ({np.mean([x['pr_t'] for x in aa]):.2f}s) | "
        f"{np.mean([x['iq_rf'] for x in aa]):.4f} ({np.mean([x['iq_t'] for x in aa]):.2f}s) | "
        f"{np.mean([x['rx_rf'] for x in aa]):.4f} ({np.mean([x['rx_t'] for x in aa]):.2f}s) |"
    )
    lines.append("")
    lines.append("### Site-Heterogeneous Long-Branch Attraction (`LG+C20+G4`, 6 replicates, Felsenstein zone)")
    lines.append("")
    lines.append("| Engine & Model | Mean RF to True Tree | Exact Tree Recovery | Mean Time |")
    lines.append("|---|---:|---:|---:|")
    lines.append(
        f"| PhyRust `LG+G4` (homogeneous) | {np.mean([x['pr_lg_rf'] for x in lba]):.3f} "
        f"| {sum(x['pr_lg_rf'] == 0 for x in lba)}/{len(lba)} | — |"
    )
    lines.append(
        f"| RAxML-NG `LG+G4` (no C20) | {np.mean([x['rx_lg_rf'] for x in lba]):.3f} "
        f"| {sum(x['rx_lg_rf'] == 0 for x in lba)}/{len(lba)} | — |"
    )
    lines.append(
        f"| **PhyRust `LG+C20+G4`** | **{np.mean([x['pr_c20_rf'] for x in lba]):.3f}** "
        f"| **{sum(x['pr_c20_rf'] == 0 for x in lba)}/{len(lba)}** | {np.mean([x['pr_c20_t'] for x in lba]):.2f}s |"
    )
    lines.append(
        f"| IQ-TREE 2 `LG+C20` | {np.mean([x['iq_c20_rf'] for x in lba]):.3f} "
        f"| {sum(x['iq_c20_rf'] == 0 for x in lba)}/{len(lba)} | {np.mean([x['iq_c20_t'] for x in lba]):.2f}s |"
    )
    lines.append("")

    lines.append("## 3. Outgroup-Free ML Rooting (`UNREST+G4` vs IQ-TREE 2 `12.12+G4`)")
    lines.append("")
    unr = data["unrest"]
    lines.append("| Engine | Exact Root Recovery | Mean Unrooted RF | Mean Root Prob | Mean Time |")
    lines.append("|---|---:|---:|---:|---:|")
    lines.append(
        f"| **PhyRust `UNREST+G4`** | **{sum(x['pr_exact_root'] for x in unr)}/{len(unr)}** "
        f"| {np.mean([x['pr_rf'] for x in unr]):.4f} | {np.mean([x['pr_root_prob'] for x in unr]):.3f} "
        f"| {np.mean([x['pr_t'] for x in unr]):.2f}s |"
    )
    lines.append(
        f"| IQ-TREE 2 `12.12+G4` | {sum(x['iq_exact_root'] for x in unr)}/{len(unr)} "
        f"| {np.mean([x['iq_rf'] for x in unr]):.4f} | — "
        f"| {np.mean([x['iq_t'] for x in unr]):.2f}s |"
    )
    lines.append("| RAxML-NG | *unsupported* | — | — | — |")
    lines.append("")

    lines.append("## 4. Support & Built-in Diagnostics Throughput")
    lines.append("")
    lines.append("| Dataset | PhyRust (`aBayes + sCF/sCF_L + χ² + RELL`) | PhyRust (`SH-aLRT + sCF + χ² + RELL`) | IQ-TREE 2 (`aBayes + SH-aLRT + sCF`) | RAxML-NG (`100 TBE boot`) |")
    lines.append("|---|---:|---:|---:|---:|")
    for s in data["support"]:
        lines.append(
            f"| {s['dataset']} | **{s['pr_abayes_scfl_comp_tests_t']:.2f}s** | {s['pr_shalrt_t']:.2f}s "
            f"| {s['iq_alrt_abayes_scf_t']:.2f}s | {s['rx_100tbe_t']:.2f}s |"
        )
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--out", type=Path, default=Path("/tmp/phyrust_bench_report"))
    parser.add_argument("--sections", default="real,gt,unrest,support",
                        help="Comma-separated sections: real,gt,unrest,support")
    args = parser.parse_args()
    wanted = set(args.sections.split(","))
    args.out.mkdir(parents=True, exist_ok=True)
    res_file = args.out / "results.json"
    data = json.loads(res_file.read_text(encoding="utf-8")) if res_file.exists() else dict(
        threads=args.threads, real=[], ground_truth={}, unrest=[], support=[]
    )
    data["threads"] = args.threads

    def save():
        res_file.write_text(json.dumps(data, indent=2), encoding="utf-8")

    with tempfile.TemporaryDirectory(prefix="phyrust_bench_") as td:
        work = Path(td)
        if "real" in wanted:
            data["real"] = bench_real_datasets(args.threads, work)
            save()
        if "gt" in wanted:
            data["ground_truth"] = bench_ground_truth(args.threads, work, n_reps=6)
            save()
        if "unrest" in wanted:
            data["unrest"] = bench_unrest_rooting(args.threads, work, n_reps=8)
            save()
        if "support" in wanted:
            data["support"] = bench_support_and_diagnostics(args.threads, work)
            save()
    if data["real"] and data["ground_truth"] and data["unrest"] and data["support"]:
        md = render_markdown(data)
        (args.out / "report.md").write_text(md, encoding="utf-8")
        print("\n" + md)
    else:
        print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()

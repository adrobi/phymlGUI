"""Recompute unrooted RF and Poisson likelihoods for the paired short panel."""
import csv
from pathlib import Path
import sys

from Bio import Phylo, SeqIO
import numpy as np

from adaptive_panel import SHORT, STRESS
from check_scale import poisson, splits
from panel7 import AA


def check(key, truth, old, new):
    if old.read_bytes() != new.read_bytes():
        raise ValueError(f"{key}: inputs differ")
    rows = {r.id: np.array([AA.index(c) for c in str(r.seq)])
            for r in SeqIO.parse(new, "fasta")}
    labels = {name: i for i, name in enumerate(rows)}
    expected = splits(Phylo.read(truth, "newick"), labels)
    result = {"case": key, "sites": len(next(iter(rows.values())))}
    for version, path in (("old", old), ("new", new)):
        stem = str(path) + ".phyrust."
        tree = Phylo.read(stem + "treefile", "newick")
        stats = dict(line.split("=", 1) for line in Path(stem + "stats").read_text().splitlines()
                     if "=" in line)
        if (stats["model"], stats["search"], stats["starts"]) != ("POISSON", "NNI", "1"):
            raise ValueError(f"{key}: unexpected search configuration")
        result["RF_" + version] = len(expected ^ splits(tree, labels))
        result["lnL_" + version] = float(stats["lnL"])
        result["seconds_" + version] = float(stats["time"].split()[0])
        error = abs(poisson(tree, rows, 0.) - result["lnL_" + version])
        if not error < .001:
            raise ValueError(f"{key}: residual {error}")
        result["residual_" + version] = error
    if result["lnL_new"] + 1e-8 < result["lnL_old"]:
        raise ValueError(f"{key}: lower likelihood")
    return result


def panel(root):
    short = root / "short"
    for key in [*SHORT, *STRESS]:
        yield check(key, root / "adaptive/inputs" / key / "truth.nwk",
                    short / ("base-" + key) / "in.fa", short / ("new-" + key) / "in.fa")
    for key in ["a2500", "a5000"]:
        yield check(key, root / "scale/inputs" / (key + ".nwk"),
                    root / "scale/new" / (key + ".fa"), short / ("new-" + key) / "in.fa")


if __name__ == "__main__":
    data = list(panel(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout, fieldnames=data[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)

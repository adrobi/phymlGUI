# <img src="icon.png" width="48" align="center"> phymlGUI

English | [Русский](README.ru.md)

Open-source desktop tool for building maximum-likelihood phylogenetic trees from FASTA files. It aligns unaligned sequences with MUSCLE, runs **PhyRust** (built-in Rust engine with AVX2/FMA acceleration, Ultrafast Bootstrap + SH-aLRT, 12 reversible DNA models, `+C10/+C20/+C60+PMSF` profile mixtures, FreeRate `+R`/`+I+R`, custom PAML matrices, `UNREST` ML rooting and single-pass diagnostics), **PhyML** (serial or MPI), **RAxML-NG** or **IQ-TREE** and shows the tree in an interactive viewer. Single files or whole folders, with a run history and parameter presets. Ready-to-run packages for Windows and Linux with all analysis programs included. English/Russian interface, dark and light themes.

![phymlGUI with PhyRust: GTR+G4, SH-aLRT + 1000 UFBoot and sCF_L on mammalian cytochrome b](docs/screenshots/phyrust_main.png)

## Features

### 1. Analysis pipeline
- **Four engines.** Choose **PhyRust**, **PhyML**, **IQ-TREE** or **RAxML-NG** in Settings.
- **Alignment on the fly:** unaligned FASTA is detected and aligned with MUSCLE before the analysis; aligned files go straight to the engine.
- **Input checks before the run:** IDs are cleaned and checked for collisions, FASTA is converted to relaxed PHYLIP, and invalid settings (a missing program, an MPI-only build without MPI, bad numbers) are listed together before anything starts.
- **Parallel computing:** MPI through `mpiexec` (Microsoft MPI, Windows) or `mpirun` (OpenMPI, Linux); the core count is pre-filled from the physical cores.
- **Live CPU monitor:** the status bar shows the system load and the load of the analysis process tree.
- **Safe cancel:** Cancel stops the whole process tree (`mpiexec` and every PhyML rank).

### 2. Tree viewer
- **Layouts:** rectangular, slanted and circular, with a distance grid and a scale in substitutions per site.
- **Supports:** bootstrap / aLRT / UFBoot values on branches, highlighting by a threshold.
- **Editing the view:** clade collapsing, rerooting on an outgroup, zoom and pan.
- **Comparison:** majority-rule consensus from bootstrap trees and Robinson–Foulds distance between two topologies.
- **Export:** PNG, SVG and PDF.

![Dark theme: 29-taxon Anolis tree with dual SH-aLRT/UFBoot supports, site-conflict overlay and sCF/sCF_L table](docs/screenshots/phyrust_dark.png)

### 3. PhyRust — built-in Rust phylogenetic engine

**PhyRust** (`0.18.0`) is a zero-dependency, single-binary (~5 MB) Rust ML engine bundled directly with phymlGUI — no OpenMPI, OpenMP DLLs, or external runtime required.

**Why PhyRust matters scientifically:** in everyday phylogenetics, researchers typically have to choose between **RAxML-NG** (raw search speed, but no `UFBoot`, no `SH-aLRT`, no `C10–C60`/PMSF profile mixtures, no `UNREST` rooting, and no built-in model selection or concordance factors) and **IQ-TREE 2** (rich models, `UFBoot2`, and diagnostics, but significantly slower on empirical protein searches and requiring multi-step CLI pipelines for `PMSF` or `sCF`). PhyRust brings both worlds together in one reproducible, cross-platform binary:

- **Full substitution model hierarchy:** all 12 reversible DNA models (`JC69`, `K80`/`K2P`, `F81`, `HKY85`/`HKY`, `TN93`/`TN`, `K81`/`K3P`, `K81UF`/`K3Pu`, `TIM2`, `TIM3`, `TVM`, `SYM`, `GTR`), non-reversible 12-parameter **`UNREST`** with **outgroup-free ML rooting**, 9 empirical AA matrices (`LG`, `WAG`, `POISSON`, `LGWAG`, `JTT`, `VT`, `MTREV`, `CPREV`, `Q.PFAM`), **custom PAML/QMaker protein matrices** (`--model CUSTOM --matrix file.dat`), empirical (`+F`) and ML-optimized (`+FO`) frequencies, discrete Gamma (`+G4`), invariant sites (`+I`), **FreeRate (`+R2..+R4` and `+I+R2..+I+R4`)**, site-heterogeneous profile mixtures **`+C10` / `+C20` / `+C60`**, **1-step `+PMSF`** (Posterior Mean Site Frequencies with `.sitefreq` export/import), **`AUTO-FULL`** automatic model selection (which also screens site-heterogeneous `+C10/+C20` mixtures on proteins), and partitioned analyses with **edge-proportional rates** (`--proportional`) and **BIC partition merging** (`--merge-partitions`).
- **Publication branch support:** Ultrafast Bootstrap (**`UFBoot`**), dual **`SH-aLRT (1000) + UFBoot`** labels (`99.2/100.0`, including 1-step `LG+C60+G4+PMSF`), `aBayes`, `SH-aLRT`, Transfer Bootstrap Expectation (**`TBE`**), and standard nonparametric bootstrap (**`FBP`**).
- **Single-pass diagnostics & tree tools:** parsimony `sCF` and likelihood-based **`sCF_L`** site concordance factors (with conflict branch overlay), gene concordance factors (**`gCF`**), per-taxon compositional homogeneity **$\chi^2$ test** (red bold tips on the tree), empirical Bayes marginal ancestral sequence reconstruction (**`ASR`**), per-edge **ML root probabilities** (`UNREST`), reproducible `--seed`, user starting trees (`--tree`), fixed-topology evaluation (`--evaluate`), and 10,000-replicate RELL topology tests (**`KH`, `SH`, `AU`, `ELW`** via `--test-trees`).

![PhyRust AUTO-FULL ModelFinder across 12 DNA models, +FO and FreeRate +I+R](docs/screenshots/phyrust_modelfinder.png)

![Outgroup-free UNREST+G4 ML rooting with per-edge root probabilities](docs/screenshots/phyrust_unrest.png)

#### Thorough benchmarks (8 threads, Linux x86_64 AVX2/FMA, `--seed 42`)

Tested head-to-head against **IQ-TREE 2.4.0** and **RAxML-NG 2.0.3** under identical substitution models (`GTR+FO+G4` on DNA so all three engines optimize equilibrium frequencies by ML; `LG+G4` on proteins). Every output topology was re-evaluated on a unified IQ-TREE 2.4.0 likelihood scale (`RF = 0.000` = identical unrooted tree; `ΔlnL > 0` = better topology than the competitor).

##### A. Empirical ML tree search (10 datasets, DNA & protein)

| Dataset | Size | Model | PhyRust (`--starts 1`) | IQ-TREE 2.4 | RAxML-NG 2.0 | Speedup vs IQ / RX | Accuracy vs IQ-TREE / RAxML-NG |
|---|---|---|---:|---:|---:|---:|---|
| `Primates_2part` | 12 × 898 nt | `GTR+FO+G4` | **0.11 s** | 0.60 s | 0.15 s | **5.3×** / **1.4×** | `RF = 0.000`, `ΔlnL = 0.00` |
| `woodmouse` | 15 × 965 nt | `GTR+FO+G4` | **0.015 s** | 0.76 s | 0.08 s | **50.7×** / **5.1×** | `RF = 0.000` *(identical tree)* |
| `Darwins-finches` | 16 × 1,123 nt | `GTR+FO+G4` | **0.022 s** | 0.60 s | 0.11 s | **27.2×** / **5.0×** | `ΔlnL = −0.08` / `−0.05` *(near-zero edges)* |
| `anolis` | 29 × 1,456 nt | `GTR+FO+G4` | **0.60 s** | 2.91 s | 1.20 s | **4.9×** / **2.0×** | `RF = 0.000` vs IQ *(+0.11 lnL vs RX)* |
| `carnivores` | 62 × 10,869 nt | `GTR+FO+G4` | **5.03 s** | 21.52 s | 16.84 s | **4.3×** / **3.3×** | `RF = 0.000`, `ΔlnL = 0.00` |
| `yeast` | 8 × 127,026 nt | `GTR+FO+G4` | **1.62 s** | 2.79 s | **1.00 s** | **1.7×** / 0.62× | `RF = 0.000`, `ΔlnL = 0.00` |
| `primates` | 7 × 3,331 aa | `LG+G4` | **0.12 s** | 0.82 s | 0.20 s | **7.1×** / **1.7×** | `RF = 0.000`, `ΔlnL = 0.00` |
| `chloroplast` | 19 × 5,144 aa | `LG+G4` | **2.70 s** | 25.74 s | 7.85 s | **9.6×** / **2.9×** | `RF = 0.062`, `ΔlnL = −0.09` *(1 ambiguous split)* |
| `Pkinase` | 38 × 419 aa | `LG+G4` | **1.25 s** | 15.77 s | 19.24 s | **12.7×** / **15.4×** | `RF = 0.000` vs IQ *(+0.04 lnL vs RX)* |
| `fn3` *(hard domain)* | 98 × 117 aa | `LG+G4` | **12.29 s** *(s8: 40.34 s)* | 83.23 s | 34.46 s *(20 starts)* | **6.8×** / **2.8×** | **s1: `+5.77 lnL` vs IQ** (`−10.29` vs RX); **s8: `−18554.7` (beats both IQ `−18571.4` & RX `−18555.4`)** |

##### B. Publication workflows: `SH-aLRT + 1000 UFBoot`, `AUTO-FULL` vs `MFP`, and 1-step `C60+PMSF`

| Workflow & Dataset | Model | PhyRust (8T) | IQ-TREE 2.4 (8T) | Speedup | Agreement / Scientific Notes |
|---|---|---:|---:|---:|---|
| **Dual `SH-aLRT + 1000 UFBoot`** (`anolis`) | `GTR+G4` | **1.34 s** | 3.26 s | **2.4×** | 26/26 splits, UFB `r = 0.984`, `MAE = 1.45%` *(no UFBoot/SH-aLRT in RAxML-NG)* |
| **Dual `SH-aLRT + 1000 UFBoot`** (`yeast`, 127k nt) | `GTR+G4` | **2.05 s** | 3.87 s | **1.9×** | 5/5 splits, SH-aLRT & UFB `r = 1.000`, `MAE = 0.00%` |
| **Dual `SH-aLRT + 1000 UFBoot`** (`primates`) | `LG+G4` | **0.15 s** | 1.04 s | **7.1×** | 4/4 splits, SH-aLRT & UFB `r = 1.000`, `MAE ≤ 0.12%` |
| **Dual `SH-aLRT + 1000 UFBoot`** (`chloroplast`) | `LG+G4` | **5.87 s** | 27.53 s | **4.7×** | 16/16 splits, SH-aLRT `r = 0.996`, UFB `r = 0.998`, `MAE = 0.67%` |
| **`AUTO-FULL` vs `-m MFP`** (`anolis`, DNA) | auto | **2.26 s** (`GTR+I+G4`) | 8.60 s (`GTR+F+I+G4`) | **3.8×** | Identical best model & likelihood (`−20167.45` vs `−20167.43`) |
| **`AUTO-FULL` vs `-m MFP`** (`primates`, AA) | auto | **0.53 s** (`MTREV+G4`) | 1.53 s (`mtVer+G4`) | **2.9×** | IQ-TREE picks built-in `mtVer` (`+165 lnL`); loadable in PhyRust via `--matrix` |
| **`AUTO-FULL` vs `-m MFP`** (`chloroplast`, AA) | auto | **70.00 s** (`Q.PFAM+C20+G4`) | 101.16 s (`LG+R4`) | **1.45×** | PhyRust automatically screens `+C10/+C20` mixtures and gains **`+721 lnL`** |
| **1-step `C60+PMSF` + dual support** (`primates`) | `LG+C60+G4+PMSF` | **0.72 s** *(1 step)* | 3.77 s *(2 steps)* | **5.3×** | 4/4 identical splits; no manual guide-tree juggling *(unsupported in RAxML-NG)* |

##### C. Ground-truth simulations (systematic bias resistance & outgroup-free rooting, 8 threads)

| Validation Suite | PhyRust | IQ-TREE 2.4 | RAxML-NG 2.0 | Scientific Conclusion |
|---|---:|---:|---:|---|
| **C20 Long-Branch Attraction** (6 × 1,000 AA, Felsenstein zone) | **`RF = 0.000` (6/6 exact)**, `3.46 s` (`LG+C20+G4`) | `RF = 0.000` (6/6 exact), `22.35 s` (`LG+C20+G4`) | `RF = 0.417` (0/6, `LG+G4`, *no C20*) | Homogeneous `LG+G4` fails LBA (`RF = 0.417`); PhyRust `C20` recovers 100% of true trees **6.5× faster than IQ-TREE 2** |
| **UNREST ML Rooting** (8 × 12 taxa × 3,000 nt) | **8/8 (100%) exact root**, `RF = 0.000`, `0.47 s` | 8/8 (100%) exact root, `RF = 0.000`, `2.06 s` (`12.12+G4`) | *unsupported* | Recovers the true root without an outgroup **4.4× faster than IQ-TREE 2** |

**Multi-core scaling (8 physical / 16 logical cores, deterministic identical `lnL` across thread counts):**
`carnivores` (`GTR+FO+G4`): `15.3 s` (1T) → `5.1 s` (4T) → **`4.6 s` (8T)**; `chloroplast` (`LG+G4`): `7.0 s` (1T) → `3.0 s` (4T) → **`2.7 s` (8T)**; `fn3` (`--starts 8`): `66.7 s` (4T) → **`41.1 s` (8T)** (`1.62×` faster over 4T while finding `−18554.7`).

**Honest limitations — when IQ-TREE 2 or RAxML-NG still make sense:**
- **Ultra-long, few-taxon DNA supermatrices:** on `yeast` (8 × 127k nt), RAxML-NG's site-parallel SIMD loop is still faster (`1.00 s` vs `1.62 s`), though PhyRust matches its exact tree (`RF = 0.000`) and beats IQ-TREE 2 (`2.79 s`).
- **Hard multi-modal short alignments:** on `fn3` (98 × 117 aa), PhyRust `--starts 1` (`12.3 s`) outperforms IQ-TREE 2 (`+5.77 lnL`, `6.8×` faster) while RAxML-NG's 20-start default (`34.5 s`) reaches `−18555.4`; set **Starting trees = 4–8** in PhyRust (`40.3 s` at 8T → `−18554.7`) to beat both.
- **Specialized model families:** IQ-TREE 2 includes built-in niche matrices and model classes not bundled in PhyRust (e.g., `mtVer`, `Q.plant`, `Q.insect`, codon models, Lie-Markov models, GHOST heterotachy). For any custom 20-state empirical protein matrix in PAML/QMaker `.dat` format, PhyRust supports `--model CUSTOM --matrix <file>`.

### 4. IQ-TREE with ModelFinder
- **Model selection:** `MFP` lets ModelFinder choose the substitution model; the chosen model, log-likelihood, gamma shape and run time appear in the Statistics tab.
- **Ultrafast bootstrap:** UFBoot supports on the tree; fewer than 1000 replicates (the UFBoot minimum) are raised to 1000 with a warning.

![IQ-TREE run with the statistics of the chosen model](docs/screenshots/iqtree.png)

### 5. Batch mode, history and presets
- **Batch mode:** a whole folder of FASTA files in one run, with a live per-file queue, statuses, retry of the failed files and an N/M summary.
- **Reports:** `phymlgui_summary.csv` and `phymlgui_summary.xlsx` with the model, taxa, log-likelihood, gamma, Ts/Tv and run time of every file.

### Working with results in 2.1.0

- RAxML-NG offers 12 nucleotide and 11 protein models, parsimony or random starts, a random seed, classic or adaptive search, FBP and TBE.
- The alignment grid uses separate palettes for DNA and proteins. The tree style editor controls line widths, colours, labels, print background and PNG resolution. Zoom and pan are linked between compared trees.
- Use Projects to annotate runs, filter the history and export selected records to JSON. ModelFinder lists weights and differences from each criterion's minimum. Excel highlights minima and plots ΔBIC for up to ten leading candidates per input.
- When update checks are enabled, a button downloads the new package beside the application and verifies its SHA-256 digest. The current version stays in place.

For a reproducible RAxML-NG run, add e.g. `"raxml_seed":"42"`, `"raxml_start":"pars"`, `"raxml_count":"2"`, `"raxml_search":"classic"` and `"raxml_metric":"tbe"`. The viewer converts the fractions in `.raxml.supportTBE` to percentages. Weights come from IQ-TREE and deltas use its rounded scores. Exported JSON includes parameters and local paths. Review it before sharing.

For RAxML-NG use `{"engine":"raxml","model":"GTR+G","support_method":"bootstrap","bootstrap_replicates":"100"}` in the CLI configuration. Set the method to `"0"` for a search without support. For IQ-TREE use `{"engine":"iqtree","model":"MFP","support_method":"both","bootstrap_replicates":"1000"}`. Dual labels show SH-aLRT first and UFBoot second. Select which value to highlight. The 0–1 scale converts fractions to percentages.

When filenames collide, new results go in a separate `phymlgui-*` directory beside the input. Retry reports include just the retried files. Double-click a history entry to see its results or right-click to restore parameters. Double-click a summary row to inspect one file. Compare information criteria only for comparable models on the same alignment.

Right-click a clade to zoom and double-click to collapse. Consensus uses unrooted splits without estimating branch lengths. A 50% threshold requires a strict majority. Normalized RF divides the size of the symmetric difference by the sum of split counts, with zero for two empty sets.

- **Run history:** every run is recorded with its parameters; a double click reopens its tree.
- **Presets:** built-in and user parameter presets, stored together with the engine.

### 6. Command line
The same pipeline without the window, for scripts and servers:

```bash
phymlgui-cli.exe --file data.fasta                  # Windows package
./phymlGUI-2.1.0-x86_64.AppImage --batch folder/    # Linux package
python phymlgui.py --file data.fasta --config preset.json
```

Settings come from the data folder; `--config` is a JSON object laid over them. Exit codes: `0` success, `1` a file failed or the run was cancelled, `2` a usage or input problem.

---

## Download

Ready-to-run packages are on the [Releases](https://github.com/adrobi/phymlGUI/releases) page; Python is not required.

- **Windows 10/11, 64-bit:** `phymlGUI-<version>-windows-x64.zip`. Unpack the whole archive and run `phymlgui.exe` (`phymlgui-cli.exe` for the command line). PhyML needs [Microsoft MPI](https://github.com/microsoft/Microsoft-MPI/releases) (`msmpisetup.exe`), also for serial runs: the bundled PhyML is an MPI build.
- **Linux x86_64:** `phymlGUI-<version>-x86_64.AppImage`. Run `chmod +x phymlGUI-*.AppImage` and start it; without FUSE add `--appimage-extract-and-run`. Built on Ubuntu 22.04 (glibc 2.35 or newer). MPI mode needs OpenMPI: `sudo apt install openmpi-bin`.
- **Checksums:** `SHA256SUMS`, verify with `sha256sum -c SHA256SUMS`.

Bundled programs (in `bin/`, licences in `licenses/`):

| Program | Windows | Linux |
| --- | --- | --- |
| [PhyRust](phyrust/) | 0.18.0 (native, zero-dep) | 0.18.0 (native, zero-dep) |
| [PhyML](https://github.com/stephaneguindon/phyml) | 3.3, MPI build | 3.3.20260528, serial and MPI builds |
| [IQ-TREE](https://github.com/iqtree/iqtree2) | 2.4.0 | 2.4.0 |
| [MUSCLE](https://github.com/rcedgar/muscle) | 5.3 | 5.3 |
| [RAxML-NG](https://github.com/amkozlov/raxml-ng) | 2.0.3, native build | 2.0.3 |

RAxML-NG is available in both the GUI and CLI. The Windows build is made from the official sources with a small patch; the sources and the patch are attached to every release (AGPL-3.0).

Settings and history are kept next to the program when that folder is writable, otherwise in `%APPDATA%\phymlGUI` (Windows) or `~/.config/phymlGUI` (Linux, `$XDG_CONFIG_HOME`). `PHYMLGUI_DATA_DIR` selects another folder.

## Installation & Quick Start (from source)

Requires **Python 3.11+** (**3.12+** on Linux: with 3.11 the interpreter aborts on exit, `bool_dealloc`, because of a reference-count bug in a C extension).

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python scripts/fetch_third_party.py --dest bin   # pinned, SHA256-verified programs
python phymlgui.py
```

Programs are looked up in `bin/` next to the app, then on `PATH`; paths can also be set in Settings.

Run the tests:

```bash
pip install -r requirements-dev.txt
python -m pytest
```

Tests that need a missing program are skipped; `PHYMLGUI_PHYML`, `PHYMLGUI_MPIEXEC`, `PHYMLGUI_IQTREE`, `PHYMLGUI_MUSCLE` and `PHYMLGUI_RAXML` point them to specific executables. The tests never touch your real settings. `scripts/make_screenshots.py` regenerates the screenshots from real runs.

## Output files

Next to each input file:

- `*_aligned.fasta`: the MUSCLE alignment (for unaligned input)
- `*.phy`: the relaxed PHYLIP passed to the engine
- `*_phyml_tree.txt`, `*_phyml_stats.txt`, `*_phyml_boot_trees.txt`: PhyML results
- `*.treefile`, `*.iqtree`, `*.log`: IQ-TREE results
- `*.raxml.bestTree`, `*.raxml.support`, `*.raxml.log` — RAxML-NG
- `*.phyrust.treefile`, `*.phyrust.stats`, `*.phyrust.boot`, `*.phyrust.signals.tsv`, `*.phyrust.composition.tsv`, `*.phyrust.tests.tsv`, `*.phyrust.roots.tsv`, `*.phyrust.sitefreq`, `*.phyrust.state`, `*.phyrust.asr.fa`, `*.phyrust.loci.treefile` — PhyRust
- `phymlgui_summary.csv`, `phymlgui_summary.xlsx`: one row per file

## Citation

If you use phymlGUI in published work, please cite the programs that did the analysis:

- **PhyML:** Guindon S, Dufayard J-F, Lefort V, Anisimova M, Hordijk W, Gascuel O. New algorithms and methods to estimate maximum-likelihood phylogenies: assessing the performance of PhyML 3.0. *Systematic Biology* 59(3):307–321, 2010.
- **IQ-TREE 2:** Minh BQ, Schmidt HA, Chernomor O, et al. IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Molecular Biology and Evolution* 37(5):1530–1534, 2020.
- **RAxML-NG:** Kozlov AM, Darriba D, Flouri T, Morel B, Stamatakis A. RAxML-NG: a fast, scalable and user-friendly tool for maximum likelihood phylogenetic inference. *Bioinformatics* 35(21):4453–4455, 2019.
- **MUSCLE 5:** Edgar RC. Muscle5: high-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. *Nature Communications* 13:6968, 2022.
- **Methods implemented in PhyRust:** Quang LS, Gascuel O, Lartillot N (*Bioinformatics* 2008, C10–C60); Hoang DT et al. (*Mol Biol Evol* 2018, UFBoot2); Wang HC et al. (*Syst Biol* 2018, PMSF); Lemoine F et al. (*Nature* 2018, TBE); Minh BQ et al. (*Mol Biol Evol* 2020, sCF/gCF); Shimodaira H (*Syst Biol* 2002, AU test).

## License

MIT License — Copyright (c) 2026 Aleksey Drobin ([@adrobi](https://github.com/adrobi)). The bundled programs keep their own licences: PhyML and MUSCLE GPL-3.0, IQ-TREE GPL-2.0, RAxML-NG AGPL-3.0 (see `licenses/` in the packages). Changes are listed in [CHANGELOG.md](CHANGELOG.md).

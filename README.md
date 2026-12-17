# <img src="icon.png" width="48" align="center"> phymlGUI

English | [Русский](README.ru.md)

Open-source desktop tool for building maximum-likelihood phylogenetic trees from FASTA files. It aligns unaligned sequences with MUSCLE, runs **PhyRust** (built-in Rust engine with AVX2/FMA acceleration, `+C10/+C20` profile mixtures, FreeRate, `UNREST` ML rooting and single-pass diagnostics), **PhyML** (serial or MPI), **RAxML-NG** or **IQ-TREE** (ModelFinder, ultrafast bootstrap) and shows the tree in an interactive viewer. Single files or whole folders, with a run history and parameter presets. Ready-to-run packages for Windows and Linux with all analysis programs included. English/Russian interface, dark and light themes.

![phymlGUI: PhyML with MPI bootstrap on mammalian cytochrome b](docs/screenshots/main.png)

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

![Dark theme, slanted layout](docs/screenshots/dark.png)

### 3. PhyRust — built-in Rust phylogenetic engine (new in 2.2.0)

**PhyRust** is a zero-dependency, single-binary (~3.3 MB) Rust ML engine bundled directly with phymlGUI — no OpenMPI or OpenMP DLLs required.

- **Models:** 6 reversible DNA models (`JC69`, `K80`, `F81`, `HKY85`, `TN93`, `GTR`), non-reversible 12-parameter **`UNREST`** with **outgroup-free ML rooting**, 9 empirical protein matrices (`LG`, `WAG`, `POISSON`, `LGWAG`, `JTT`, `VT`, `MTREV`, `CPREV`, `Q.PFAM`), site-heterogeneous empirical profile mixtures **`+C10` / `+C20`** (Quang et al., 2008), discrete Gamma **`+G4`**, **FreeRate `+R2..+R4`**, invariant sites **`+I`**, empirical frequencies **`+F`**, automatic model selection (`AUTO-BIC`/`AIC`/`AICc`), and partitioned analyses with **edge-proportional partition rates** (`--proportional`).
- **Fast branch support:** `aBayes`, `SH-aLRT`, Transfer Bootstrap Expectation (**TBE**), and classic Felsenstein bootstrap (**FBP**).
- **Single-pass diagnostics (with dedicated GUI tabs):** parsimony `sCF` and likelihood-based **`sCF_L`** site concordance factors (with conflict overlay directly on the tree), per-taxon compositional homogeneity **$\chi^2$ test**, multi-start **RELL topology tests (`KH`, `SH`, `ELW`)**, and per-edge **ML root probabilities** for `UNREST`.

#### Head-to-head benchmarks (4 threads, Linux x86_64 AVX2/FMA)

All output topologies were re-evaluated on a unified IQ-TREE 2.4.0 scale (`RF = 0.000` means identical unrooted topology). Reproducible via `python scripts/benchmark_engines.py --threads 4`.

| Dataset / Suite | Model | PhyRust | IQ-TREE 2.4 | RAxML-NG 2.0 | PhyML (1T) | Topology Accuracy |
|---|---|---:|---:|---:|---:|---|
| `woodmouse` (15 × 965 nt) | `GTR+G4` | **0.12 s** | 0.53 s | 0.04 s | 0.12 s | `RF = 0.000`, `ΔlnL = 0.00` |
| `yeast` (8 × 127k nt) | `GTR+I+G4` | **4.98 s** | 8.25 s | 0.49 s | — | `RF = 0.000`, `ΔlnL = 0.00` |
| `primates` mtDNA (7 × 3,331 AA) | `MTREV+R3` | **0.16 s** | 1.03 s | 0.12 s | — | `RF = 0.000`, `ΔlnL = +0.08` |
| `chloroplast` (19 × 5,144 AA) | `CPREV+G4` | **5.50 s** | 40.55 s | 8.20 s | 91.41 s | `RF = 0.000`, `ΔlnL = 0.00` |
| `Pkinase` (38 × 419 AA) | `LG+G4` | **3.07 s** | 23.92 s | 4.43 s | 156.77 s | `RF = 0.000` vs IQ *(+1.24 lnL vs RX)* |
| `fn3` (98 × 117 AA, short noisy) | `LG+G4` | **7.62 s** | 106.23 s | 8.59 s | — | `lnL = −18578.7` *(RX −18575.4, IQ −18571.4)* |
| `sim-100` (100 × 500 AA) | `LG+G4` | **3.50 s** | 49.52 s | 8.19 s | — | `RF = 0.000`, `ΔlnL = 0.00` |
| `large-1000` (1,000 × 1,024 AA) | `LG+G4` (NNI) | **14.95 s** | 42.30 s (`-fast`) | `>300 s` | — | `RF = 0.000` across all 997 splits |
| **AA `LG+G4` sim** (6 × 24 taxa) | `LG+G4` | **0.92 s** | 9.43 s | 0.97 s | — | Identical true-tree `RF = 0.0079` |
| **C20 LBA sim** (6 × Felsenstein zone) | `LG+C20+G4` | **4.42 s** | 39.55 s | *no C20* | *no C20* | **`RF = 0.125`** (vs `0.417` under `LG+G4`) |
| **UNREST ML rooting** (8 × 12 taxa) | `UNREST+G4` | **2.44 s** | 2.64 s (`12.12`) | *unsupported* | *unsupported* | **8/8 (100%) exact root**, `RF = 0.000` |
| **Diagnostics pass** (`chloroplast`) | `CPREV+G4` + `aBayes` + `sCF/sCF_L` + $\chi^2$ + RELL | **8.12 s** (`5.65 s` SH-aLRT) | 40.79 s *(2 passes)* | 234.0 s *(100 TBE)* | — | All diagnostics in a single run |

**Choosing an engine in phymlGUI:**
- **PhyRust** — fastest default choice for protein alignments (`LG`/`WAG`/`MTREV`/`CPREV`/`Q.PFAM` + `FreeRate`), site-heterogeneous `+C10/+C20` LBA resistance (**~9× faster than IQ-TREE 2**), outgroup-free `UNREST` ML rooting, large protein trees (1,000+ taxa), and instant single-pass diagnostics (`sCF/sCF_L`, $\chi^2$, RELL, `aBayes`/`SH-aLRT`).
- **IQ-TREE 2** — best for `UFBoot2`, `+C60`/PMSF, codon models, `ModelFinder` over 500+ models, and ultra-deep stochastic search on short, noisy multi-taxon alignments.
- **RAxML-NG** — fastest for short/medium DNA SPR searches and large-scale standard FBP/TBE bootstrapping.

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
- `*.phyrust.treefile`, `*.phyrust.stats`, `*.phyrust.signals.tsv`, `*.phyrust.composition.tsv`, `*.phyrust.tests.tsv`, `*.phyrust.roots.tsv` — PhyRust
- `phymlgui_summary.csv`, `phymlgui_summary.xlsx`: one row per file

## Citation

If you use phymlGUI in published work, please cite the programs that did the analysis:

- **PhyML:** Guindon S, Dufayard J-F, Lefort V, Anisimova M, Hordijk W, Gascuel O. New algorithms and methods to estimate maximum-likelihood phylogenies: assessing the performance of PhyML 3.0. *Systematic Biology* 59(3):307–321, 2010.
- **IQ-TREE 2:** Minh BQ, Schmidt HA, Chernomor O, et al. IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Molecular Biology and Evolution* 37(5):1530–1534, 2020.
- **MUSCLE 5:** Edgar RC. Muscle5: high-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. *Nature Communications* 13:6968, 2022.

## License

MIT License — Copyright (c) 2026 Aleksey Drobin ([@adrobi](https://github.com/adrobi)). The bundled programs keep their own licences: PhyML and MUSCLE GPL-3.0, IQ-TREE GPL-2.0, RAxML-NG AGPL-3.0 (see `licenses/` in the packages). Changes are listed in [CHANGELOG.md](CHANGELOG.md).

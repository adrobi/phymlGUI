# Changelog

All notable changes to phymlGUI are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versioning is
[SemVer](https://semver.org/).

## [2.3.0] — 2026-12-20

Major release shipping **PhyRust 0.19.0** alongside full GUI integration.

### Added
- **Ultrafast Bootstrap (`--support ufb`) and Dual Publication Support (`--support sh-alrt+ufb`)** (UFBoot2-style; Minh et al., 2013; Hoang et al., 2018) with bootstrap-guided frontier expansion, constant-memory streaming RELL, deterministic polytomy tie-breaking, `.phyrust.boot` export, and dual `SH-aLRT/UFBoot` branch labels across DNA, protein, FreeRate, `+C10/+C20/+C60`, `PARTITIONED`, and `+PMSF` models (1.8×–10.5× faster than IQ-TREE 2 `-bb 1000`, `r = 0.988–1.000`, `MAE = 0.0%–1.6%`).
- **Complete 12-model reversible DNA hierarchy + `+I+R` + Custom PAML/QMaker matrices**: added `K81` (`K3P`), `K81UF` (`K3Pu`), `TIM2`, `TIM3`, `TVM`, and `SYM` (all verified against IQ-TREE 2 to `< 0.013` lnL), invariant+FreeRate combinations (`+I+R2`, `+I+R3`, `+I+R4`), and `--matrix <FILE>` (`--model CUSTOM`) to load any external 20-state PAML/QMaker `.dat` empirical protein matrix.
- **Reproducible seeds, user starting/fixed trees, and custom topology test sets**: added `--seed <u64>`, `--tree <FILE>` (starting tree), `--evaluate` (fixed-tree branch/parameter/ASR/sCF/gCF optimization, IQ-TREE `-te` / RAxML-NG `--evaluate` equivalent), and `--test-trees <FILE>` (10,000-rep RELL KH/SH/AU/ELW tests on user candidate trees, IQ-TREE `-z` equivalent) with full GUI controls.
- **ML equilibrium frequency optimization (`+FO`)** for DNA and protein models (`F81+FO`, `HKY85+FO`, `K81UF+FO`, `TN93+FO`, `TIM2+FO`, `TIM3+FO`, `TVM+FO`, `GTR+FO`, `LG+FO`, `WAG+FO`, `JTT+FO`, `VT+FO`, `MTREV+FO`, `CPREV+FO`, `Q.PFAM+FO`, `CUSTOM+FO`), matching IQ-TREE 2 `+FO` and RAxML-NG `+FO`.
- **Extended fast ModelFinder (`AUTO-FULL`, `AUTO-FULL-BIC`, `AUTO-FULL-AIC`, `AUTO-FULL-AICc`)**: two-stage guide-tree screening across all 9 empirical protein matrices / all 12 reversible DNA models, `+FO`, FreeRate (`+R2..+R4` and `+I+R2..+I+R4`), and site-heterogeneous profile mixtures (`+C10`, `+C20`), followed by full ML tree search on the winning model.
- **`+C60` empirical profile mixture** (Quang, Gascuel & Lartillot, 2008; 60 AA frequency profiles) and **EM mixture weight optimization (`+W`)** for `+C10+W`, `+C20+W`, `+C60+W`, and `LGWAG+W` (cross-verified against IQ-TREE 2 `LG+FMIX{C60pi1..60}` to `< 2e-3` lnL).
- **PMSF site-heterogeneous approximation (`+PMSF`; Wang et al., 2018)** for `+C10`, `+C20`, and `+C60` (e.g. `LG+C60+W+G4+PMSF`), with IQ-TREE-compatible `.sitefreq` export and `--sitefreq` import (cross-verified against IQ-TREE 2 `-fs` to `4.6e-5` lnL; 6.0× faster than full `LG+C60+G4` on `primates`).
- **Greedy BIC partition merging (`--merge-partitions`)**: PartitionFinder / `MFP+MERGE`-style automatic partition merging with $O(m^2)$ cached pair scoring, `--proportional` support, and `.phyrust.best_scheme.txt` export.
- **Gene Concordance Factors (`--gcf`; Minh et al., 2020)**: per-partition ML locus trees (`.phyrust.loci.treefile`, handling missing taxa per locus) and exact `gCF / gDF1 / gDF2 / gDFP / gN` columns in `signals.tsv` (verified against IQ-TREE 2 `--gcf`), with `sCF ↔ sCF_L ↔ gCF` overlay switching in `TreeViewerWidget`.
- **Empirical Bayes marginal Ancestral Sequence Reconstruction (`--asr`; Yang, Kumar & Nei, 1995)**: $O(n)$ up/down marginal posterior state reconstruction for DNA, protein, FreeRate, mixture, and partitioned models, exporting IQ-TREE-compatible `.state`, `.asr.fa`, and `.asr.treefile` (verified against IQ-TREE 2 `-asr` to `0.00e+00` across all nodes, sites, and states).
- **Approximately Unbiased (AU) topology test (`p_AU`; Shimodaira, 2002)**: 10-scale multiscale RELL bootstrap ($r \in [0.5, 1.4]$) with weighted least squares curvature correction added to `tests.tsv` and the **Topology tests** GUI tab alongside `KH`, `SH`, and `ELW`.
- **Interactive partition file editor (`PartitionDialog`)**: GUI table builder with one-click codon (`1+2+3`, `1+2 / 3`) and split presets, live overlap/bounds validation, and direct save-and-apply from `ParamsPanel`.
- **Built-in alignment trimming** (`phyml_core/trimming.py`) integrated into `AlignmentDialog` with `gappy`, `smart-gap` (ClipKIT-style parsimony-informative preservation), and `strict` modes, live removed-column highlighting, gap statistics, and one-click "Save trimmed & use".
- **Interactive diagnostic links to `TreeViewerWidget`**: `sCF ↔ sCF_L ↔ gCF` conflict overlay switcher, red bold leaf highlighting for $\chi^2$ composition-failed taxa, and clickable `ML Rooting` candidate rows that reroot the displayed tree directly on the selected split with posterior root probability annotation.
- **Native ARM64 NEON SIMD protein kernels** (`phyrust/src/simd.rs`) for Apple Silicon and ARM64 Linux with `PHYRUST_PORTABLE=1` fallback.

### Changed
- **AVX2 4-wide DNA SIMD + Power-of-Two Lazy Threshold Scaling + Zero-Alloc `score_flat`** (`phyrust/src/simd.rs`, `phyrust/src/ml.rs`, `phyrust/src/linked.rs`): dedicated AVX2/FMA 4-state DNA pruning and 4×4-transposed derivative kernels, exact $2^{170}$ lazy threshold rescaling eliminating >99.9% of `ln()`/division calls across both DNA and proteins, reusable scratch stacks in `score_flat`, and deduplicated SPR passes (`woodmouse` `0.016s` / 32× faster than IQ-TREE 2; `anolis` `0.308s` / 10× faster; `yeast` 127k `1.53s` / 2.2× faster than IQ-TREE 2).
- **Deep wide-radius SPR + Stochastic NNI Ratchet** (`phyrust/src/linked.rs::deep_protein_spr`): expanded SPR search bands `(2..4, 5..10, 11..24)` with 3-round stochastic NNI valley-escape for short noisy multi-taxon domains (`fn3` single-start jumped `+23.5 lnL` to `-18565.66` in `14.2s`, beating IQ-TREE 2 `-18571.43` in `108.2s` by `+5.8 lnL` at 7.6× higher speed).
- **8–16+ core thread scaling & concurrency-scoped profile caching** (`phyrust/src/linked.rs`, `phyrust/src/ml.rs`, `phyrust/src/selection.rs`, `phyrust/src/pmsf.rs`): lifted hardcoded 4-thread caps in protein SPR (`SprWorkspace`, `paired_protein`) and multi-start batching (`start_width`) while strictly preserving the RAM cache budget, and fixed DNA/PMSF directed-profile cache budgeting to divide by concurrent active searches/models rather than total thread count (`carnivores` 62×10,869 nt sped up 5.2× from `24.2s` to `4.64s` at 8T; `fn3 --starts 8` scaled from `66.7s` at 4T to `41.1s` at 8T, reaching `-18554.7` and beating both IQ-TREE 2 and RAxML-NG).
- **$O(n)$ `UNREST` ML rooting and rooted branch sweeps** (`phyrust/src/unrest.rs`): postorder+preorder directional message passing for all $2n-3$ candidate roots and upper/lower message passing for all $2n-2$ rooted branches (8.5× end-to-end speedup on `anolis` `UNREST+G4`, `< 1e-11` exactness vs brute-force pruning).
- **Updated README & fresh v2.3.0 screenshots** (`README.md`, `README.ru.md`, `docs/screenshots/phyrust_*.png`): added EN/RU light & dark screenshots showcasing PhyRust `SH-aLRT+UFBoot`, `AUTO-FULL` ModelFinder, `sCF/sCF_L`, and `UNREST+G4` ML rooting alongside thorough 8-thread benchmarks.
- **UI polish** (`phyml_ui/tree_viewer.py`, `phyml_ui/results_panel.py`): wrapped multi-part tree legend notes onto separate lines to prevent horizontal clipping and sorted the `Root (ML)` table by ascending `ΔlnL` by default.

### Fixed
- **GTR substitution rate convergence** (`phyrust/src/ml.rs`, `phyrust/src/linked.rs`): added joint 5-rate rescaling against `GT=1.0`, continued model optimization while `model_gain > 2e-2`, added local-bracketed Brent (`maximize_local`) cutting model-parameter evaluations 3–4×, and enabled fused 4-state Newton-Raphson branch optimization for DNA in `linked.rs` (eliminated the `--starts 1` stagnation on 127k-site `yeast`, matching IQ-TREE 2 and RAxML-NG).
- Corrected `aBayes` branch support scale (`fraction`) in `MainWindow` when loading PhyRust trees.

## [2.2.0] — 2026-12-18

### Added
- **PhyRust 0.18.0** built-in Rust phylogenetic engine (zero external DLL/MPI dependencies, AVX2/FMA acceleration, 3.2×–6.8× core speedup over baseline):
  - Empirical protein substitution matrices: `LG`, `WAG`, `POISSON`, `LGWAG`, `JTT`, `VT`, `MTREV`, `CPREV`, `Q.PFAM` (all verified against IQ-TREE 2 to `< 1e-4` lnL).
  - Empirical site-heterogeneous profile mixtures **`+C10`** and **`+C20`** (Quang, Gascuel & Lartillot, 2008) with a high-precision cyclic Jacobi symmetric eigensolver.
  - **FreeRate** rate heterogeneity (`+R2`, `+R3`, `+R4`) for both DNA and proteins.
  - Non-reversible 12-parameter DNA model **`UNREST`** (Yang, 1994) with outgroup-free ML rooting across all $2n-3$ candidate edges, rooted Newick export and `.phyrust.roots.tsv` posterior root probabilities.
  - Partitioned analyses with **edge-proportional partition rates** (`--proportional`).
  - Modern branch support methods: **`aBayes`**, **`SH-aLRT`**, **TBE** (Transfer Bootstrap Expectation) and classic FBP bootstrap.
  - Single-pass built-in phylogenetic diagnostics: parsimony `sCF` and likelihood-based **`sCF_L`** (Mo et al., 2023), per-taxon compositional homogeneity **$\chi^2$ test** (`.composition.tsv`), and multi-start **RELL topology tests (`KH`, `SH`, `ELW`)** (`.tests.tsv`).
- Dedicated auto-hiding GUI diagnostic tabs in `ResultsPanel`: **Site conflicts** (with dynamic `sCF_L / sDF1_L / sDF2_L` columns), **Composition**, **Topology tests**, and **ML Rooting**, plus full English and Russian translations.
- Reproducible head-to-head multi-engine benchmark suite (`scripts/benchmark_engines.py`).

### Fixed
- Replaced deprecated `locale.getdefaultlocale()` in `phyml_core/i18n.py`.
- Enforced UTF-8 PHYLIP/Newick reading and writing for PhyRust on Windows and non-UTF-8 locales.
- Fixed potential 64-bit integer overflow in quartet product computation in `phyrust/src/signal.rs` and added `--no-signals`.

## [2.1.0] — 2026-12-13

- Select PhyML, IQ-TREE or RAxML-NG in Settings. IQ-TREE can report SH-aLRT and UFBoot together. The history records the effective bootstrap count.
- Preview FASTA sequences, the majority consensus and identifier conflicts before a run. Repeated analyses preserve earlier results. The queue shows overall progress.
- Compare runs by model, likelihood and available information criteria. Inspect ModelFinder candidates and export the run summary, statistics, model scores and related history to Excel.
- Compare trees side by side, filter shared splits, set a consensus threshold and export rerooted trees as Newick. RF uses the symmetric difference of unrooted split sets and rejects unmatched or duplicate taxa.
- Optionally check for a new GitHub release at startup. This setting defaults to off.

- RAxML-NG offers 12 nucleotide and 11 protein models, parsimony or random starts, a random seed, classic or adaptive search, FBP and TBE.
- The alignment grid uses separate palettes for DNA and proteins. The tree style editor controls line widths, colours, labels, print background and PNG resolution. Zoom and pan are linked between compared trees.
- Use Projects to annotate runs, filter the history and export selected records to JSON. ModelFinder lists weights and differences from each criterion's minimum. Excel highlights minima and plots ΔBIC for up to ten leading candidates per input.
- When update checks are enabled, a button downloads the new package beside the application and verifies its SHA-256 digest. The current version stays in place.

## [2.0.0] — 2026-10-31

A new window, a second engine, an interactive tree viewer and ready-to-run
packages for Windows and Linux with all analysis programs included.

### Added
- IQ-TREE 2 engine: ModelFinder (`MFP`), ultrafast bootstrap with the
  1000-replicate minimum enforced, the chosen model and statistics in the window
- Tree viewer: rectangular, slanted and circular layouts, distance grid and
  scale, support threshold highlighting, clade collapsing, rerooting on an
  outgroup, majority-rule consensus from bootstrap trees, Robinson–Foulds
  comparison, PNG/SVG/PDF export
- Run history (double click reopens a tree) and built-in and user parameter
  presets
- Batch queue with per-file statuses, retry of the failed files and an Excel
  (`.xlsx`) summary next to the CSV one
- Command line without the window: `--file`, `--batch`, `--config`,
  `--version`, documented exit codes
- Linux support: XDG data folder, `mpirun` (OpenMPI), tools on `PATH`
- Release packages built by GitHub Actions: a Windows zip
  (`phymlgui.exe` and `phymlgui-cli.exe`) and a Linux AppImage, each with
  PhyML, IQ-TREE 2.4.0, MUSCLE 5.3 and RAxML-NG 2.0.3; `SHA256SUMS`; the
  RAxML-NG sources and Windows patch attached to every release
- Native Windows build of RAxML-NG 2.0.3, checked against the official Linux
  build (same best tree, likelihood, bootstrap replicates)
- Light and dark themes (following the system) with an accent colour

### Changed
- Two-pane window: parameters, recent files, presets and history on the left;
  the tree, log, statistics, summary and queue on the right
- Settings and history live in a data folder (next to the program when it is
  writable, otherwise `%APPDATA%\phymlGUI` or `~/.config/phymlGUI`); settings
  and history found in the working folder are copied there once
- All settings are checked before a run and every problem is listed at once
- The analysis core no longer depends on Qt; Cancel stops the whole process
  tree, MPI ranks included

### Fixed
- Crash when starting a run from an empty input
- IQ-TREE UFBoot and model errors
- Tree drawing: internal nodes at their own depth, non-overlapping supports,
  circular layout of polytomies
- On Linux the serial PhyML is used when MPI is off, and child programs no
  longer inherit the libraries of the package

## [1.2] — 2026-10-24

### Added
- Batch mode for a folder of FASTA files with a CSV summary
- MPI autodetection, automatic core count and a live CPU monitor
- One-line statistics summary after each run

### Changed
- Migrated the GUI from PyQt5 to PySide6 and split the code into modules

## [1.1] — 2026-04-11

### Added
- MPI support, a single English/Russian program with `locales.json`

## [1.0] — 2026-04-11

First release: a Windows GUI for the MUSCLE → PhyML pipeline.

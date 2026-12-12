# Changelog

All notable changes to phymlGUI are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versioning is
[SemVer](https://semver.org/).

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

# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/).

The tool was developed intermittently over an extended period before its first
public release; the public history of this repository begins with the code
prepared for that release.

## [Unreleased]

### Changed
- Draft pre-registration (protocol 1.1): resized from a cluster to one laptop with a declared budget of 1,080 wall-clock hours, using measured ORCA timings. The r²SCAN-3c prescreening is dropped and B97-3c energies choose the reference conformers (3.5 kcal/mol window, at most 25); at most 100 CREST conformers are kept. Arm B keeps 150 molecules, with a budget rule that may lower it to no fewer than 100 after the pilot; arm A becomes optional. The hypotheses are unchanged.
- Draft pre-registration, after a literature check:
  - "complete ensembles" became "CREST ensembles";
  - the stale limit of 200 conformers became 100;
  - single points are stated to use the CREST geometries;
  - the choice of ⟨|μ|⟩ is explained;
  - the paragraph on the reference functional now matches the benchmark paper and data;
  - the AUC half-width estimate is corrected to 0.08–0.11.
- `validation/analyze.py`: recall at 30% counts ties at the cut-off proportionally, as the benchmark does. Result keys of the arm-A summary are renamed from `complete` to `crest`.

### Added
- `benchmark/dipole_level_check.md`: ORCA 6.1.1 spot check of what the upstream dipole files contain.
- Benchmark section J (`energy_gap_errors` in `summary.json`): energy-gap errors against DLPNO-CCSD(T), and the MMFF94 result without 57 molecules with outlying force-field energies. No earlier number changed.
- `benchmark/RESULTS.md`: provenance of the benchmark (molecule sets, PM7 preselection, B3LYP-D3BJ/def2-SVP geometries) and a reference list.
- `validation/power.py`: simulated power of H1 for different arm-B sizes.
- `validation/pipeline/orca_windows.sh`: runs the Windows build of ORCA from WSL, so the pipeline works on one Windows laptop. Checked with CREST 3.0.2, xtb 6.8.0 and ORCA 6.1.1.

### Fixed
- Method labels in the benchmark:
  - the upstream "MP2" dipoles are Hartree–Fock (SCF) dipoles of the MP2 jobs, and are now labelled HF/cc-pVTZ;
  - the "DLPNO" dipoles are called dipoles of the DLPNO jobs, because their density level is not documented upstream;
  - the range-separated hybrid is called ωB97X-D3, as in the benchmark paper, instead of ωB97X-D;
  - MP2 energies are labelled RI-MP2/cc-pVTZ.
- Limitation 3 now distinguishes how the shared B3LYP-D3BJ/def2-SVP geometries affect DFT, GFN2-xTB and force fields.
- The reachability filter is described as an observation in this dataset, not a guarantee.
- USAGE no longer calls 1 kcal/mol a typical DFT error.
- SOURCES no longer cites the CNBPCT figure by a number that differs between manuscript versions.

## [0.3.2] - 2026-12-01

### Changed
- README: a short Context section on the research that led to the tool.

## [0.3.1] - 2026-12-01

### Changed
- Pre-registration: the planned resizing of the protocol to a workstation compute budget
  is described in section 10, next to the cost estimate it changes, instead of in a
  notice at the top. The freeze command uses `python` instead of the `py` launcher.
- CITATION.cff lists only the concept DOI, which always resolves to the latest archived version.
- The changelog describes how the tool was developed before its first public release.

## [0.3.0] - 2026-11-30

### Changed
- Report and screen pages use a plain academic layout: serif type, rule-only tables, no coloured panels or grey captions, and no em or en dashes. The screen marks groups above the tolerance in an explicit column.
- The README is now a short overview; the full reference moved to `docs/USAGE.md`.
- Without `--target`, the conformer with the largest local sensitivity |∂mean/∂E| is varied (previously: the last row).
- The report's geometry panel compares the target with the lowest-energy other conformer of the current preview.
- The command-line summary labels the robustness results as referring to the saved scenario.
- `conformerlens.crest` checks `--charge`, `--multiplicity`, `--temperature` and related options before reading any file, and names the option in the error.
- Packaging uses an SPDX license expression (`license = "MIT"`, setuptools 77 or newer).
- Draft pre-registration: H2 is inconclusive when fewer than 29 molecules are out of reach, and the choice of reference functional is described as an assumption.

### Added
- `--rank-by critical` for `--screen`: ranks groups by the critical energy error, most fragile first.
- Robustness to errors in all relative energies at once:
  - `--tolerance` now works for a single group. It reports the critical energy error: the exact smallest per-conformer error bound that can move the mean by the tolerance, plus a first-order estimate. With `--screen`, every group gets this value as an extra column.
  - `--energy-sd` and `--gap-scale-sd` run a Monte Carlo with independent per-conformer noise and one shared factor that rescales all gaps. It reports mean percentiles, the probability that each conformer is lowest, and the probability of exceeding the tolerance. The per-conformer probability is added to `conformer_weights.csv`.
  - A new report section shows these results.
- CREST/xtb import (`python -m conformerlens.crest`, also installed as `conformerlens-crest`). It reads `crest_conformers.xyz`, xtb `xtbopt.xyz` files or any XYZ file with energies on the comment lines (wildcard patterns, natural order). Property values come from a `conformer,value` table or from xtb outputs (`--xtb-dipoles`). The result is a validated ConformerLens folder with `sources.txt` (input hashes).
- Duplicate notices for repeated minima. Exact repeats (same numbering, distances and handedness) can be dropped with `--drop-duplicates`. Permuted or mirror-image copies are only reported.
- Tests on unmodified CREST and xtb output from four public projects (`tests/data/real/`, with their licenses).
- Single-structure `.xyz` geometry files. Bonds are inferred from distances for display; this reproduces the MOL bond tables exactly for 610 of 622 benchmark molecules, and for the other 12 it adds a single extra bond.
- `examples/crest_format/`: the CNBPCT ensemble in CREST layout, with a test that the import reproduces the CSV route exactly.
- Headless-browser tests for the bundled and generated reports (skipped when no Chromium-family browser is found).
- Ruff linting and a wider CI matrix (Python 3.10, 3.12, 3.14 on Linux and Windows).
- Benchmark: robustness checks (error thresholds, temperature, relative error) and a screen that uses only 2D structure.
- Benchmark: screening by the critical energy error (AUC 0.88 against 0.81 for the earlier score, paired ΔAUC CI above zero). No at-risk molecule is found among the 49% whose mean cannot move by the tolerance. Figure 3 now shows this curve.
- Benchmark: CI check that the published `summary.json` is reproduced from the committed tables.
- `validation/`: a pre-registered prospective test of the critical-energy-error screen. It contains the protocol, hypotheses H1–H3 with decision rules, a reproducible selection (150 new molecules from the wwPDB Chemical Component Dictionary, a 10-molecule pilot and 30 benchmark molecules), a CREST → xtb → ORCA pipeline, and a standard-library analysis tested end to end on synthetic output. It is not frozen yet.
- `CITATION.cff` and this changelog.

### Fixed
- The worst-case scan lost the weight of conformers far above the minimum (about 20 kcal/mol at 298 K), which made the "exact" extremes and the critical energy error wrong in such cases. Prefix and suffix sums are now accumulated separately. No published benchmark number changed.
- The critical energy error raised an error, and stopped a whole `--screen` run, when the tolerance lay within rounding of the largest possible shift.
- Duplicate detection grouped structures by chaining, so `--drop-duplicates` could drop a structure that differs from the one kept. Every member must now match the group's kept structure directly.
- With tied minimum-energy conformers, the screen now shows the value that the single-conformer deviation refers to.
- Documentation: the outputs table, the 2ε meaning of the critical energy error, the range for GFN2 and ANI weights (9 to 13%), and outdated references were corrected.
- Benchmark: recall values now count ties at the cut-off proportionally. With the default numpy sort, the order of equal scores changed between numpy 2.4 and 2.5, which moved the recall of the integer-valued "conformers within 1 kcal/mol" score (now 5%, 11% and 16% instead of 6%, 12% and 19%). No other published number changed.

## [0.2.0] - 2026-11-26

### Added
- Any scalar property via `property_name`, `property_value`, `property_unit` and `property_protocol`. Charged species are allowed for properties other than dipole magnitudes.
- `--screen` mode: ranks every `molecule_id`/`state_id` group in one CSV by its single-conformer deviation. `--tolerance` flags groups. Writes `screen.csv`, `screen.json` and `screen.html`.
- Root-mean-square value √⟨μ²⟩ for dipole magnitudes, and the single-conformer deviation in every run.
- The complete ten-conformer CNBPCT example with full-precision dipoles, plus `examples/screen_demo.csv`.
- `benchmark/`: an error-budget analysis on 611 molecules of the Folmsbee–Hutchison conformer benchmark.

### Changed
- `scenario.json` keys are now property-neutral: `mean`, `rms`, `derivative_per_kcal`, `q05`/`q50`/`q95` (previously `mean_D`, `derivative_D_per_kcal`, `q05_D`, …).
- `conformer_weights.csv` uses `property_value`, `scenario_derivative_per_kcal` and `baseline_leave_one_out_mean`.

### Deprecated
- The `dipole_D` and `dipole_protocol` columns. They are still read as a dipole magnitude in debye.

## [0.1.0] - 2026-11-19

### Added
- First release: Boltzmann weights and the mean dipole magnitude for one conformer group, a single-conformer energy shift, a Gaussian uncertainty on one energy gap, leave-one-out means, and a standalone HTML report.

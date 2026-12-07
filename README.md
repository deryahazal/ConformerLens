# ConformerLens

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24710676.svg)](https://doi.org/10.5281/zenodo.24710676)

**One conformer, one number, and possibly the wrong one.**

ConformerLens shows how much a computed molecular property depends on the conformers and relative energies behind it. It also tells you which molecules need a full conformer ensemble before you spend the compute.

![Averaging with approximate energies vs. picking one conformer](benchmark/results/figures/fig1_method_ladder.png)

## Context

In computational materials research a molecule is often represented by a single
optimised geometry, although rotating one bond can make polar groups reinforce or
partly cancel each other. Working with flexible side chains and donor-acceptor
structures, I wanted to know how far that one choice decides what is concluded about
the molecule. ConformerLens makes the choice visible and measures its effect.

## What the benchmark shows

Dipole moments of 611 molecules from a public conformer benchmark, against a reference of DLPNO-CCSD(T) energies and B3LYP dipoles ([full analysis](benchmark/RESULTS.md)):

- **The lowest-energy conformer alone is off by more than 0.5 D for 1 molecule in 9**, even at the coupled-cluster level.
- **Averaging with DFT energies cuts those errors by about 5×** (2% of molecules), more than any improvement in the energy method of a single conformer.
- **Force-field weights are no better than no weights at all** (16% versus 17%).
- **A cheap screen finds the molecules at risk.** From GFN2 energies and B97-3c dipoles, the *critical energy error* reaches AUC 0.88. It sets aside half of the molecules, and none of them was at risk.

These are preliminary: the benchmark has at most 10 preselected conformers per molecule, electronic energies and DFT geometries, and the critical-energy-error screen was introduced after a first look at these data. A pre-registered test on new molecules with CREST conformer ensembles is being prepared in [`validation/`](validation/).

## What it does

- Boltzmann-weighted mean of any per-conformer scalar property, compared with the single minimum-energy conformer
- Energy shifts, leave-one-out means and local sensitivities, in an offline interactive report
- Exact worst case: the smallest error in all energies that can move the mean by your tolerance
- Monte Carlo with correlated energy errors
- Batch screening of many molecules, ranked by risk (`--rank-by critical`)
- Import from CREST and xtb, with duplicate detection

Pure Python 3.10+, no dependencies.

## Quick start

Open **`START_HERE.html`** in a browser: it is a ready-made report on a molecule whose ensemble dipole swings between 4.4 and 7.9 D depending on the energy method.

Or run it on the examples:

```bash
python -m conformerlens examples/cnbpct_dlpno.csv --electronic --tolerance 0.5 -o my_report
python -m conformerlens examples/screen_demo.csv --electronic --screen --tolerance 0.5 --rank-by critical -o my_screen
python -m conformerlens.crest crest_conformers.xyz --xtb-dipoles "conf_*/xtb.out" --molecule-id mol -o mol_lens
```

Each run writes `report.html` (or `screen.html`), together with CSV and JSON files, into a new folder.

## Documentation

| | |
|---|---|
| [Usage guide](docs/USAGE.md) | Input format, all options, outputs, and what the numbers mean |
| [Benchmark analysis](benchmark/RESULTS.md) | Methods, figures, robustness checks and limitations |
| [Validation](validation/) | Draft pre-registration and compute pipeline |
| [Changelog](CHANGELOG.md) | Version history |

## License

MIT for code and synthetic data ([LICENSE](LICENSE)). Benchmark data keep their upstream MIT license ([examples/UPSTREAM-LICENSE.txt](examples/UPSTREAM-LICENSE.txt)). How to cite: [CITATION.cff](CITATION.cff), archived on Zenodo as [doi:10.5281/zenodo.24710676](https://doi.org/10.5281/zenodo.24710676).

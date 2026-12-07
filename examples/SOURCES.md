# Example data

The synthetic two-state example (`two_state.csv`) is original. All other inputs come from the conformer benchmark of Folmsbee and Hutchison ([doi:10.1002/qua.26381](https://doi.org/10.1002/qua.26381)), repository [ghutchis/conformer-benchmark](https://github.com/ghutchis/conformer-benchmark) at revision `0109c8ec7cff3c10d3617ed65392fffc81492755`. The upstream MIT license is included in [UPSTREAM-LICENSE.txt](UPSTREAM-LICENSE.txt). The files were written by [`benchmark/make_examples.py`](../benchmark/make_examples.py).

## `cnbpct_dlpno.csv` and `cnbpct_b3lyp.csv`

- Molecule `omegacsd_CNBPCT` (neutral), all ten conformers in the benchmark.
- Absolute electronic energies, copied as printed in [`energies/ccsdt.txt`](https://github.com/ghutchis/conformer-benchmark/blob/0109c8ec7cff3c10d3617ed65392fffc81492755/energies/ccsdt.txt) (DLPNO-CCSD(T)/cc-pVTZ) and [`energies/b3lyp-tz.txt`](https://github.com/ghutchis/conformer-benchmark/blob/0109c8ec7cff3c10d3617ed65392fffc81492755/energies/b3lyp-tz.txt) (B3LYP-D3BJ/def2-TZVP). They contain no Gibbs correction.
- Dipole magnitudes: B3LYP-D3BJ/def2-TZVP values from `dipoles/b3lyp-tz-dipole.txt`, the same in both files. That upstream file does not name conformers. Each value was assigned to a conformer by its position among the molecule's lines in the B3LYP energy file. The assignment reproduces the 1.41 D (rmsd45) and 9.78 D (rmsd92) of the CNBPCT figure in the paper (Figure 8 or 9, depending on the manuscript version). ORCA single points on these two geometries reproduce both values within 0.003 D ([`benchmark/dipole_level_check.md`](../benchmark/dipole_level_check.md)). Across the benchmark it was checked against an independent geometry-based dipole estimate ([`benchmark/validate_mapping.py`](../benchmark/validate_mapping.py)).
- Geometries: the ten `rmsd*-opt.mol` files from `geometries/Neutral_jobs/omegacsd_CNBPCT/`, with input coordinate frames preserved. rmsd45 has the antiparallel carbonyl arrangement and rmsd92 the parallel one.
- The temperature of 298.15 K is a demonstration setting for the electronic-energy model.

## `screen_demo.csv`

- Eleven neutral molecules, ten conformers each, chosen to span low and high single-conformer error in the reference analysis.
- Energies: `energy = −(GFN2-xTB atomization energy)` in kcal/mol, from the `gfn2` column of `data-final.csv`. These are single points at the benchmark's DFT geometries.
- Dipoles: B97-3c magnitudes from `dipoles/b973c-dipole.txt`, assigned by position in the same way as above.
- These are deliberately cheap inputs. For comparison, the reference single-conformer errors (DLPNO-CCSD(T) energies with B3LYP dipoles) are in [`benchmark/results/per_molecule.csv`](../benchmark/results/per_molecule.csv).

## `crest_format/`

- `cnbpct_ensemble.xyz` is **not the output of a CREST run**. It holds the ten CNBPCT conformers above, written the way CREST writes `crest_conformers.xyz`: one XYZ block per conformer, lowest energy first, and the energy in hartree on the comment line. Coordinates are those of the MOL files. The energies are the DLPNO-CCSD(T)/cc-pVTZ values of `cnbpct_dlpno.csv`.
- `dipoles_b3lyp.csv` gives the B3LYP-D3BJ/def2-TZVP dipole magnitude for each position in that file. `benchmark_id` names the original conformer and is ignored by the importer.
- Importing these two files with `python -m conformerlens.crest` must give the same result as `cnbpct_dlpno.csv`, and `tests/test_crest.py` checks that it does.

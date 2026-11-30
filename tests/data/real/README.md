# Real program output used in the tests

These files were written by CREST and xtb in other people's projects. They are copied unchanged from public repositories, with each repository's license file next to them, so the importer is tested against real output rather than files written to match it. Nothing here comes from this project's own calculations.

| Folder | Source repository and commit | License | What it holds |
|---|---|---|---|
| `deepsolv/` | [Tuttlelab/DeepSolv](https://github.com/Tuttlelab/DeepSolv) `61537bb`, `Data/Crest_DFT_Level/3_prot_gas/` | Unlicense | `crest_conformers.xyz`: a 2-conformer CREST ensemble (16 atoms) |
| `obelix_L18/` | [EPiCs-group/obelix-tutorial](https://github.com/EPiCs-group/obelix-tutorial) `7d8ebe1`, `3_OBeLiX/CREST/L18/` | MIT | `crest_conformers.xyz` (17 conformers, 97 atoms) and CREST's own `crest.energies` for cross-checking |
| `hessfit_butane/` | [emanuelefalbo/HessFit](https://github.com/emanuelefalbo/HessFit) `690c2d5`, `examples/xtb_screening/conf_{000,001,004,006,012}/` | MIT | `xtbopt.xyz` and `xtb.out` (xtb 6.7.1) for five of twenty optimizations of n-butane. They include exact repeats of one minimum and copies with permuted hydrogens. |
| `arc/` | [ReactionMechanismGenerator/ARC](https://github.com/ReactionMechanismGenerator/ARC) `04d5aac`, `arc/testing/sp/NCC_xTB.out` | MIT | A single-point xtb 6.5.1 output, for the dipole parser |

What the tests check (`tests/test_real_outputs.py`):
- Both CREST ensembles are read completely. The obelix relative energies agree with `crest.energies` to within its printed precision.
- CREST's own (already deduplicated) ensembles raise no duplicate notice.
- The xtb dipole block is read in both xtb versions (1.440 D for the ARC molecule).
- The butane optimizations are sorted into exact repeats, which may be merged, and permuted or mirror-image copies, which are only reported.

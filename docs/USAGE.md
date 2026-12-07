# ConformerLens usage guide

Everything about inputs, options and outputs. For an overview, see the [README](../README.md).

## The demo

**Open `START_HERE.html`** in your browser. It shows all ten published conformers of `omegacsd_CNBPCT` with DLPNO-CCSD(T) energies and B3LYP dipoles. **Original energies** gives the reference mean of 4.365 D. The minimum-energy conformer alone (rmsd29, 1.878 D) is 2.49 D below it. **Saved scenario** lowers the high-dipole conformer rmsd91 by 1 kcal/mol, and the mean rises to 6.744 D. An error of 1 kcal/mol is large for DFT but typical of GFN2-xTB: against DLPNO-CCSD(T), relative conformer energies in the benchmark are off by 0.28 kcal/mol on average with B3LYP-D3BJ/def2-TZVP and by 0.82 kcal/mol with GFN2-xTB.

## Run from source

Python 3.10 or newer, no external dependency. From the repository root (on Windows `py` can replace `python`):

```bash
python -m conformerlens examples/two_state.csv --target B --shift -0.40 --sigma 0.30 --seed 2026 -o analysis_demo
python -m conformerlens examples/cnbpct_dlpno.csv --electronic -o analysis_cc
python -m conformerlens examples/cnbpct_b3lyp.csv --electronic -o analysis_dft
python -m conformerlens examples/screen_demo.csv --electronic --screen --tolerance 0.5 -o screen_demo
```

Open `report.html` (or `screen.html`) inside the new output folder. `python -m pip install .` installs a `conformerlens` command. To run the checks, use `python -m unittest discover -s tests -v`.

## Reproducible examples

| Input | Boltzmann mean at 298.15 K | Minimum-energy conformer | Single − mean |
|---|---:|---|---:|
| Synthetic Gibbs energies, A = 1.50 D, B = 4.50 D, B 0.30 kcal/mol above A | 2.628 D | A, 1.500 D | −1.128 D |
| Same input, B shifted by −0.40 kcal/mol | 3.126 D | B, 4.500 D | +1.374 D |
| CNBPCT, 10 conformers, DLPNO-CCSD(T)/cc-pVTZ electronic energies | 4.365 D | rmsd29, 1.878 D | −2.487 D |
| CNBPCT, 10 conformers, B3LYP-D3BJ/def2-TZVP electronic energies | 7.935 D | rmsd91, 9.720 D | +1.785 D |

In both CNBPCT tables the dipoles are fixed at B3LYP-D3BJ/def2-TZVP, so only the energy method changes. The two energy methods disagree by 3.6 D on the ensemble mean. They also disagree on which conformer is lowest. Source links, methods and file provenance are in [examples/SOURCES.md](../examples/SOURCES.md). The bundled `START_HERE.html` is rebuilt with:

```bash
python -m conformerlens examples/cnbpct_dlpno.csv --electronic --target rmsd91 --shift -1.0 --sigma 0.5 \
    --tolerance 0.5 --energy-sd 0.5 --gap-scale-sd 0.2 -o analysis_showcase
```

## Screening many molecules

With `--screen`, one CSV may hold many `molecule_id`/`state_id` groups. Each group is evaluated separately. By default the groups are ranked by the **single-conformer deviation**, |property of the minimum-energy conformer − Boltzmann mean|. `--tolerance X` flags groups whose deviation exceeds X and adds each group's critical energy error (see below), the smallest per-conformer energy error that can move its mean by X. `--rank-by critical` (with `--tolerance`) ranks by that critical energy error instead, most fragile first, with groups that are out of reach last; this was the better screen in the benchmark. The flag still refers to the deviation. The output folder holds `screen.csv`, `screen.json` and a static `screen.html`. All groups must report the same property in the same unit.

The intended use is triage with cheap inputs: decide where a full ensemble or better relative energies are worth the cost. `examples/screen_demo.csv` holds 11 benchmark molecules with GFN2-xTB energies and B97-3c dipoles. At a 0.5 D tolerance the screen flags 6 groups. In the reference calculation (DLPNO-CCSD(T) energies, B3LYP dipoles), 7 of the 11 molecules exceed 0.5 D. All 6 flagged groups are among those 7. The one at-risk molecule the deviation misses is omegapdb_1is0, which it ranks last. With `--rank-by critical`, the 7 at-risk molecules take ranks 1 to 7, omegapdb_1is0 at rank 6. In the 611-molecule benchmark the deviation ranking separates at-risk molecules with ROC AUC 0.81 and the critical energy error with AUC 0.88, and none of the molecules marked as out of reach was at risk (see [benchmark/RESULTS.md](../benchmark/RESULTS.md)). Both are heuristics, not guarantees.

## Importing CREST and xtb results

`conformerlens.crest` turns a conformer ensemble into a ConformerLens input folder.

**Structures.** One or more XYZ files: `crest_conformers.xyz`, xtb's `xtbopt.xyz` files, or any XYZ file with the energy on each comment line. The energy is read as the first word (CREST) or after `energy:` (xtb), in hartree by default. Quoted wildcard patterns such as `"conf_*/xtbopt.xyz"` are expanded in natural order (`conf_2` before `conf_10`), which also works in PowerShell.

**Property values.** Either
- `--properties table.csv`, a CSV with the columns `conformer` and `value`. `conformer` is the 1-based position of the structure or the generated ID (`conf001`, `conf002`, …), so values from ORCA, Gaussian or any other program can be pasted in; or
- `--xtb-dipoles`, xtb output files, one per structure and in the same order. The total dipole in debye is read from the last `molecular dipole` block. This was tested on outputs of xtb 6.5.1 and 6.7.1.

```bash
python -m conformerlens.crest crest_conformers.xyz --properties dipoles.csv \
    --molecule-id my_molecule --property-protocol "B97-3c" -o my_molecule_lens
python -m conformerlens.crest "conf_*/xtbopt.xyz" --xtb-dipoles "conf_*/xtb.out" \
    --molecule-id my_molecule --energy-protocol "GFN2-xTB" -o my_molecule_lens
python -m conformerlens my_molecule_lens/conformers.csv --electronic -o my_molecule_report
```

The output folder holds `conformers.csv`, one XYZ file per conformer and `sources.txt`, which lists the SHA-256 of every input file and any duplicate notices. Every conformer needs a property value; to leave structures out, delete them from the input first.

**Repeated minima.** Separate optimizations often land in the same minimum, and counting each copy would weight that minimum by how often it was found. Among structures whose energies agree within 0.05 kcal/mol (CREST's own threshold), the importer reports two kinds of groups:
- *Duplicates*: same atom numbering, every interatomic distance within 0.125 Å, and the same handedness. `--drop-duplicates` keeps the lowest-energy member of each group.
- *Same distance pattern*: the sorted distance lists agree, but the numbering or handedness differs. These are either one conformer with permuted atoms (for example a rotated methyl group) or distinct mirror-image conformers such as gauche+ and gauche−. The importer cannot tell these apart, so it only reports them and never merges them.

CREST's own `crest_conformers.xyz` is already deduplicated and normally triggers neither notice. Defaults describe a plain CREST run (`--energy-protocol CREST_GFN2-xTB`, `--environment gas`, electronic energies at 298.15 K, a dipole magnitude in D). Set them explicitly when your energies come from a different level, a solvent model or a free-energy workflow (`--energy-kind gibbs --standard-state "1 M"`). Degeneracies are set to 1: how often CREST finds a rotamer is a search statistic, not a physical degeneracy. Mirror-image conformers of an achiral molecule (such as gauche+ and gauche−) are physically distinct and equally populated; count them through the structures you keep, not through the degeneracy column. After `pip install .` the same tool is also available as `conformerlens-crest`.

`examples/crest_format/` contains the ten CNBPCT conformers written in this layout (DLPNO-CCSD(T) energies with B3LYP dipoles). Importing it reproduces the `cnbpct_dlpno.csv` result exactly (4.365 D). The importer is also tested on unmodified CREST and xtb output from four public projects (see `tests/data/real/README.md`).

## Bring your own CSV

One UTF-8 CSV with one row per distinct conformer. Use decimal points and quote any field that contains a comma. Within a group, use a consistent energy zero. Geometries are optional.

| Field(s) | Meaning |
|---|---|
| `molecule_id`, `state_id`, `conformer_id` | A group is one `molecule_id` + `state_id`. `conformer_id` must be unique within its group. The user declares protonation state, bonding and stereochemistry. |
| `charge`, `multiplicity` | Integers, constant within a group. Positive spin multiplicity. Dipole magnitudes require charge 0 because they depend on the origin for ions. Other properties accept any charge. |
| `energy`, `energy_unit`, `energy_kind` | Absolute or commonly referenced values. Units: `kcal/mol`, `kJ/mol` or `hartree`. `energy_kind` is `gibbs` or `electronic`. |
| `temperature_K`, `energy_protocol`, `environment`, `standard_state` | Must match within a group. Include basis, solvation model and thermal corrections in the protocol ID. Enter `not_applicable_E` for the standard state of an electronic-energy proxy. |
| `property_name`, `property_value`, `property_unit`, `property_protocol` | One scalar property per conformer, for example `dipole magnitude` in `D`, or `13C shift C7` in `ppm`. Name, unit and protocol must match within a group. The property method may differ from the energy method. A name containing "dipole" or a unit of `D`/`debye` is treated as a dipole magnitude: neutral charge and a nonnegative value are required. |
| `degeneracy`, `degeneracy_note` | Optional, defaults to 1. A positive integer. A value above 1 needs a reason. Do not count states already included in the free energy a second time. |
| `geometry_file`, `source` | Optional. Geometry files are relative V2000 `.mol` or single-structure `.xyz` paths under the CSV folder. For XYZ files, bonds are inferred from interatomic distances (1.2 × the sum of covalent radii) and used only for drawing. Source text is carried into the JSON and the report. |

**Files from version 0.1.** The older columns `dipole_D` and `dipole_protocol` are still accepted in place of the four `property_*` columns. They are read as a dipole magnitude in debye. A file may not mix both forms.

Limits: 1,000 conformers per group and 200,000 rows per file. Without `--screen`, the file must contain exactly one group. The reader rejects missing values, non-finite numbers, repeated conformer IDs and conflicting group metadata. Distinct IDs can still refer to duplicate geometries. Checking identity, conformer coverage, kinetic accessibility and physical degeneracy remains part of preparing the table.

## What the results mean

For molar energies, `w_i ∝ g_i exp[−(G_i−G_min)/(RT)]`, and the reported observable is the Boltzmann mean `sum(w_i × P_i)`. For dipole magnitudes the report also shows the root-mean-square value `sqrt(sum(w_i × μ_i²))`, the quantity that enters dielectric (Debye) analyses. The **single-conformer deviation** is |P_min − mean|. When several conformers tie for the minimum, the largest deviation among them is reported. Ties in minimum energy and ties in largest population are reported separately, because a degeneracy above one can make these sets differ. The local derivative is `−w_i(P_i−mean)/(RT)`.

A Gibbs-energy run assumes equilibrium at the supplied temperature, in the recorded environment and standard state, so use free energies evaluated at that temperature. An electronic-energy run requires the explicit `--electronic` flag and stays labeled as a sensitivity model. All weights are conditional on the supplied conformer list.

- `--target ID --shift X` adds X kcal/mol to one conformer relative to the unchanged group. With no explicit target, the conformer with the largest local sensitivity |∂mean/∂E| is selected (the first such row on a tie). The report shows the updated minimum, weights, single-conformer deviations and mean.
- `--sigma S --draws N --seed SEED` adds a normal offset with SD S kcal/mol to that target gap, centered on the saved shift. Other conformers, their energies and all property values stay fixed. The 5th/50th/95th percentiles are conditional sensitivity results. The simulation also estimates the chance that the target is the unique minimum-energy state. The recorded interval belongs to the command-line run; moving the browser slider updates only the deterministic preview.
- The omission column recomputes the baseline mean over the surviving conformers for each possible single deletion. A one-row group has a blank omission value.

**Robustness to errors in all energies.** The options above move one conformer at a time. Two further options ask how robust the saved scenario is when every relative energy may be wrong at once. Property values stay fixed in both.

- `--tolerance X` (in the property unit) gives the **critical energy error**, a measure introduced with ConformerLens: the smallest bound ε such that, if every conformer energy may be off by up to ε kcal/mol in either direction, some combination of errors moves the mean by X. This is an exact worst case, not a sample. The extreme mean is reached when the conformers whose value lies above the mean move one way and the rest the other, so scanning the conformers sorted by value finds it. A first-order estimate X / Σ|∂mean/∂E| is reported alongside. If X is larger than the distance from the mean to the largest or smallest value, no energy error can reach it and the result is empty. Because each conformer energy may move by ε on its own, the gap between two conformers may change by up to 2ε. Compare 2ε, not ε, with published errors in relative energies.
- `--energy-sd S` and `--gap-scale-sd G` run a Monte Carlo with correlated errors. Each draw multiplies every relative energy by one shared factor exp(G·z₀), which models a method that systematically stretches or compresses all gaps (G = 0.2 is roughly ±20%). It then adds independent noise S·zᵢ kcal/mol to each conformer. The report gives the 5th–95th percentiles of the mean, the probability that each conformer is the lowest, the probability that the minimum changes, and, with `--tolerance`, the probability that the mean moves by more than X. `--draws` and `--seed` apply. A shared scale factor alone never reorders conformers, so it moves the mean only through the weights.

## Outputs

| File | Contents |
|---|---|
| `conformer_weights.csv` | Baseline and scenario relative energies and weights, property values, degeneracy, local derivative under the saved scenario, and baseline mean after each omission. With `--energy-sd` or `--gap-scale-sd`, also each conformer's probability of being the lowest under energy noise (`scenario_prob_lowest_under_energy_noise`). |
| `scenario.json` | Input SHA-256, original CSV fields, property metadata, protocols, geometry hashes, parameters, summaries (mean, RMS, single-conformer deviation), and the optional results of `--sigma` (`uncertainty`), `--tolerance` (`error_budget`) and `--energy-sd`/`--gap-scale-sd` (`energy_uncertainty`). |
| `report.html` | Standalone interactive report for the imported data. Target and shift are editable. A download button saves the current numerical preview separately. |
| `screen.csv`, `screen.json`, `screen.html` | With `--screen`: one ranked row per group. Columns: mean, RMS, minimum-energy conformer, single-conformer deviation, whether it exceeds the tolerance (`flagged`), the critical energy error (`critical_energy_error_kcal`, with `--tolerance`; empty when out of reach), value range, largest weight, and the steepest slope with the conformer that has it. |
| `conformers.csv`, `geometries/`, `sources.txt` | From `conformerlens.crest`: the converted input table, one XYZ file per conformer, and the SHA-256 of every input file with any duplicate notices. |

Each run writes to a **new** directory, so existing reports are preserved. Source CSV and MOL files are never modified.

## Status and licensing

Version 0.3.0 added the CREST/xtb importer, XYZ geometries, the critical energy error, correlated energy sampling and a plain academic report layout; version 0.2.0 added general scalar properties, the `--screen` mode and the RMS dipole (see `CHANGELOG.md`). The release includes analytical, regression, browser and real-output tests, ten published geometries, a synthetic case and a screening demo. Still future work: external validation against experimental equilibria, an independent GoodVibes comparison, reading property values from more program outputs (ORCA, Gaussian), and recognizing permuted copies of the same conformer, which needs alignment with atom permutations. The bundled demo needs no network connection.

Original code and synthetic data use the [MIT license](../LICENSE). Upstream geometry and energy data keep the [benchmark license](../examples/UPSTREAM-LICENSE.txt).

## Türkçe hızlı başlangıç

`START_HERE.html` dosyasını tarayıcıda aç. Sürgü yalnızca seçtiğin konformerin enerjisini değiştirir; özellik değerleri sabit kalır. Minimum enerjili yapının değerini, ağırlıklı ortalamayı ve aralarındaki farkı okuyabilirsin. Çok sayıda molekülü taramak için `--screen --tolerance 0.5 --rank-by critical` kullan. Kendi verin için `examples/` klasöründeki CSV dosyalarından birini kopyalayıp aynı başlıklarla doldur.

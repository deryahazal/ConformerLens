# Pre-registration: prospective validation of the critical-energy-error screen

**Status: DRAFT — not yet frozen.** Freezing is described in section 9. Section 10 records how the protocol was resized to the available compute before freezing. Until freezing, anything in this document may change. After freezing, changes are allowed only through `DEVIATIONS.md`.

All numerical settings live in [`protocol.json`](protocol.json). The pipeline and the analysis read that file, so this document and the code cannot drift apart. Where they disagree, `protocol.json` wins, and the disagreement is a deviation to be recorded.

## 1. Background

On the Folmsbee–Hutchison conformer benchmark (Int. J. Quantum Chem. 121, e26381; 611 neutral molecules, [benchmark/RESULTS.md](../benchmark/RESULTS.md)), a molecule is "at risk" when reporting its lowest-energy conformer misses the Boltzmann mean dipole by more than 0.5 D. The *critical energy error*, a measure introduced with ConformerLens, is the smallest per-conformer energy error that can move the mean by 0.5 D. Computed from cheap inputs (GFN2-xTB energies, B97-3c dipoles), it separated at-risk molecules with AUC 0.88 [0.85–0.91]. It also found no at-risk molecule among the 49% whose mean cannot move by 0.5 D at all.

That score was introduced *after* the first assessment, on the same data. Its performance may therefore be optimistic. In addition, the benchmark has at most 10 preselected conformers per molecule, DFT geometries and electronic energies. This study tests the screen prospectively on new molecules with CREST conformer ensembles (Pracht, Bohle and Grimme, Phys. Chem. Chem. Phys. 22, 7169, 2020) and a realistic workflow.

## 2. Hypotheses

Confirmatory, evaluated on arm B only:

- **H1 (discrimination).** The primary score ranks at-risk molecules above the others. The lower bound of the 95% bootstrap interval of its AUC is **> 0.70**.
- **H2 (safe negative filter).** Among molecules whose mean cannot move by the tolerance ("out of reach"), at-risk molecules are rare. The one-sided 95% Clopper–Pearson upper bound of their share is **≤ 0.10**.
- **H3 (secondary: improvement).** The primary score outperforms the earlier "single − mean" score computed from the same inputs. The lower bound of the paired 95% bootstrap interval of the AUC difference is **> 0**.

Exploratory, reported without decision rules:

- **E1.** Recall when the 30% most fragile molecules are flagged. On the benchmark this was 84%.
- **E2.** The same scores with free xtb (GFN2) dipoles instead of B97-3c dipoles.
- **E3.** The secondary label: the error of an ensemble average with GFN2 weights.
- **E4.** Arm A: single-conformer errors with CREST ensembles compared with the benchmark's 10-conformer values for the same molecules. This asks whether the benchmark findings are conservative. Levels of theory and geometries differ, so the comparison is descriptive.
- **E5.** Sensitivity of the labels to the reference: DLPNO-CCSD(T) energies on the lowest reference conformers, and GFN2 mRRHO free-energy corrections, where these were computed.

## 3. Design

| Group | Molecules | Purpose | Analysed? |
|---|---:|---|---|
| Arm B | 150 new molecules, not in the benchmark | Confirmatory tests H1–H3, exploratory E1–E3 and E5 | Yes, once all runs are finished |
| Pilot | 10 further new molecules | Debugging the pipeline, measuring cost | Never; results may be inspected freely |
| Arm A | 30 benchmark molecules (15 at risk, 15 not, by the benchmark reference) | Exploratory E4 | Yes, descriptive only. Optional: computed after arm B, only if the compute budget allows |

**Sample size.** H1 needs enough at-risk molecules. The benchmark prevalence was 11%. The selection filters (4–10 rotatable bonds, at least two N/O atoms) favour flexible, polar molecules, where the prevalence should be higher. With 150 molecules and an assumed 15–20% prevalence, about 20–30 are expected to be at risk, which gives an AUC interval half-width of roughly 0.08–0.11 (Hanley–McNeil approximation for a true AUC of 0.85–0.88).

A simulation of the pre-registered H1 test ([`power.py`](power.py): binormal scores, 300 repetitions) gives these probabilities that H1 is supported, for a true AUC of 0.85:

| Prevalence | N = 60 | N = 80 | N = 100 | N = 150 |
|---|---:|---:|---:|---:|
| 15% | 0.01 | 0.18 | 0.43 | 0.83 |
| 20% | 0.11 | 0.54 | 0.70 | 0.89 |
| 25% | 0.36 | 0.68 | 0.81 | 0.95 |

For a true AUC of 0.80 the probabilities are lower (0.54 to 0.64 at N = 150). This is why arm B keeps 150 molecules and the compute is reduced per molecule instead (section 10).

- If fewer than **15** arm-B molecules are at risk, H1 and H3 are reported as *inconclusive (underpowered)*, not as failed.
- If fewer than **29** arm-B molecules are out of reach, H2 is reported as *inconclusive*. Below 29, even zero at-risk molecules cannot bring the 95% upper bound under 0.10. With CREST ensembles of up to 100 conformers, far fewer molecules may be out of reach than the 49% seen with the benchmark's 10 conformers.
- **Setting the size after the pilot.** The compute budget is declared in `protocol.json` (`compute`): 1,080 wall-clock hours (45 days) on one laptop. After the pilot, N is the largest number up to 150 for which N × (median pilot wall-clock hours per molecule) ÷ (molecules run at once) fits the budget, but never below 100. Arm B is the first N molecules of the frozen random order. This decision uses only the pilot's measured cost, never any arm-B result, and N is recorded in `DEVIATIONS.md` before the first arm-B calculation.

## 4. Molecule selection

- **Arm B and pilot.** These come from the wwPDB Chemical Component Dictionary (CC0). The exact file, its download date and its SHA-256 are recorded in `selection/arm_B_source.json` before any calculation. [`select_molecules.py`](select_molecules.py) applies the filters in `protocol.json`:
  - elements C, H, N, O, F, S, Cl, Br; neutral, no radicals, one fragment;
  - 14–32 heavy atoms, 4–10 rotatable bonds, at least two N + O atoms;
  - no unassigned stereocentres.
  
  It removes every molecule whose InChIKey connectivity layer matches a benchmark molecule (`benchmark_inchikeys.txt`). It then shuffles the remaining pool with seed 2030 and takes the first 150 for arm B. With seed 2031 it then takes the next 10 for the pilot.
- **Arm A.** Benchmark molecules are stratified by the benchmark's `err_single > 0.5`, and 15 per stratum are drawn with seed 2032.
- **Source used (recorded 2026-11-26).** The source is `components-pub.sdf.gz` from `https://files.wwpdb.org/pub/pdb/data/monomers/`, last modified 2026-11-21, SHA-256 `b05718b6…62e82b` (full value in `selection/arm_B_source.json`).
  - 51,736 components were read. 15,106 passed the filters, 118 of them were benchmark molecules, and 14,931 unique molecules were eligible.
  - The selection reproduces byte for byte. All 190 selected molecules embed and are neutral.
  - The wwPDB usage policy places "data files contained in the PDB archive" under CC0 1.0. The dictionary is distributed as part of that archive, but the policy does not name it explicitly.
- **Failures are not replaced.** A molecule fails when embedding, CREST or a reference calculation fails after one retry with the same settings, or when fewer than one reference conformer remains. Failures are listed with the stage and reason, and the analysis uses the molecules that completed. If more than 20% of arm B fails, this is reported prominently.

## 5. Computational protocol

The protocol is the same for all groups. It is implemented in [`pipeline/`](pipeline/), and software versions are recorded per run.

1. **Start structure.** RDKit ETKDGv3 embedding (seed 2033), with stereochemistry as given in the SMILES.
2. **Conformer search.** `crest start.xyz --gfn2 --ewin 6.0` (GFN2-xTB, gas phase). At most the 100 lowest CREST conformers are kept. CREST samples the conformer space stochastically, so these ensembles are thorough but not guaranteed to be complete. All later calculations are single points at the CREST (GFN2-xTB) geometries; nothing is re-optimized with DFT.
3. **Cheap inputs for the screen.**
   - GFN2 energies are taken from the CREST ensemble.
   - B97-3c dipoles come from ORCA single points on every kept conformer.
   - xtb (GFN2) dipoles come from `xtb --gfn 2` single points (secondary).
4. **Prescreening.** The B97-3c energies from step 3 choose the reference conformers. No separate prescreening calculation is run.
5. **Reference.** ωB97X-D3/def2-TZVP single points (ORCA, RIJCOSX), which give both energy and dipole. They run on conformers within 3.5 kcal/mol of the lowest B97-3c energy, at most 25, lowest first. Conformers outside this window carry zero reference weight. At 298 K a conformer 3.5 kcal/mol above the minimum carries a relative Boltzmann factor below 0.3%. The window is wider than the 3.0 kcal/mol first planned with r²SCAN-3c prescreening, because B97-3c conformer energies are less accurate.
6. **Optional, exploratory (E5).**
   - DLPNO-CCSD(T)/cc-pVTZ single points on reference conformers within 2.0 kcal/mol (at most 15).
   - xtb `--hess` mRRHO corrections.

The ωB97X-D3 reference is chosen for cost, and it is an assumption, not a tested choice. The benchmark paper also names its range-separated hybrid ωB97X-D3/def2-TZVP, but its molecule-level inputs are not published, so whether it is exactly ORCA's `wB97X-D3` cannot be checked. In the benchmark, ensemble means with its energies (and B3LYP dipoles) differed from DLPNO-CCSD(T) by more than 0.5 D in 1.5% of molecules [0.7–2.5%]. Its dipoles differed from the correlated dipoles of the DLPNO jobs by more than 0.5 D in 5.0% of molecules [2.7–7.7%], at the benchmark's DFT geometries. Here the geometries come from GFN2-xTB. Exploratory analysis E5 checks the reference energies against DLPNO-CCSD(T) on the lowest conformers.

## 6. Outcomes

All definitions use electronic energies at 298.15 K and dipole magnitudes in debye. The mean is the Boltzmann mean of the dipole magnitude, ⟨|μ|⟩, as in the benchmark. Dielectric measurements give the root-mean-square value √⟨μ²⟩ instead; in the benchmark the two differed by a median of 0.004 D, and by more than 0.5 D for one molecule in 611.

- **Reference mean:** the Boltzmann mean over the reference conformers, with reference energies and reference dipoles.
- **Primary label (at risk):** the dipole of the lowest-energy reference conformer differs from the reference mean by more than 0.5 D. A molecule with a single reference conformer is not at risk.
- **Secondary label (E3):** the mean with GFN2 weights over the reference conformers, using reference dipoles, differs from the reference mean by more than 0.5 D.
- **Primary score:** the critical energy error at tolerance 0.5 D, from GFN2 energies and B97-3c dipoles of all kept CREST conformers, computed by `conformerlens.core.critical_energy_error` (package version recorded). Smaller means more fragile. "Out of reach" ranks as the least fragile.
- **Comparison score (H3):** the single-conformer deviation from the same cheap inputs.

## 7. Analysis

The analysis is implemented in [`analyze.py`](analyze.py), uses only the Python standard library and the `conformerlens` package, and is tested on synthetic data before any real data exist.

- **AUC** is the Mann–Whitney statistic, with ties counted as one half.
- **Intervals** are percentile bootstrap intervals over molecules: 2,000 resamples, seed 2029. Resamples without both classes are skipped. H3 uses paired resamples.
- **H2** uses the exact one-sided Clopper–Pearson upper bound at 95%.
- **Recall at 30% (E1):** molecules are sorted from most to least fragile, the top 30% (rounded) are flagged, and the at-risk share caught is reported. Molecules tied with the score at the cut-off are counted proportionally, as in the benchmark.
- **Verdicts.** For each hypothesis the output is *supported*, *not supported* or *inconclusive (underpowered)*, with the numbers behind it.
- **No other confirmatory tests.** Anything else is reported as exploratory.

## 8. Deviations

After freezing, every change to `protocol.json`, the pipeline or the analysis is recorded in `DEVIATIONS.md`, with its date, its reason and whether any arm-B result had been seen. The paper reports all deviations.

## 9. Freezing and registration

Freezing happens before the first arm-B calculation:

1. Arm B and the pilot are selected, and `selection/` is complete (`arm_A.csv`, `arm_B.csv`, `pilot.csv`, `arm_B_source.json`).
2. The status line at the top of this file is changed to "FROZEN on <date>".
3. `python validation/freeze.py` writes `FROZEN.sha256`, which holds the SHA-256 of this document, `protocol.json`, the selection files, the pipeline and the analysis code.
4. Everything is committed and the commit hash is noted here.
5. Recommended: the same files are registered on a public registry such as OSF Registries, so the date is independently verifiable.

## 10. Compute budget and timeline

All calculations run on one laptop (Intel Core i7-13700H, 6 performance and 8 efficiency cores, 16 GB RAM), not on a cluster. The first draft of this protocol needed about 23,000 core-hours, so before freezing it was resized to this machine (protocol version 1.1). The hypotheses did not change.

**Measured cost.** Single points on pilot molecule P005 (41 atoms; RDKit/MMFF geometry; ORCA 6.1.1, 6 MPI processes; wall-clock time of one run, including start-up):

| Method | Wall clock | Role |
|---|---:|---|
| B97-3c | 149 s | Cheap dipoles and reference selection, on every kept conformer |
| r²SCAN-3c | 91 s | First-draft prescreening, dropped |
| ωB97X-3c | 518 s | Considered as a cheaper reference; it was not cheaper here |
| ωB97X-D3/def2-TZVP (RIJCOSX) | 529 s | Reference |

**Changes from the first draft, all decided before any arm-B or pilot result:**
- The separate r²SCAN-3c prescreening is dropped. B97-3c energies, which are computed anyway, choose the reference conformers, with a wider window (3.5 instead of 3.0 kcal/mol).
- At most 100 CREST conformers are kept (first draft: 200), and at most 25 reference conformers (first draft: 40).
- The reference level stays ωB97X-D3/def2-TZVP, because the measured cost of ωB97X-3c offered no saving.
- Arm A becomes optional and runs after arm B.
- Arm B keeps 150 molecules, because the power simulation in section 3 drops sharply below that. Its final size follows the budget rule in section 3.

**Expected cost.** For 60 kept and 20 reference conformers: about 2.5 hours of B97-3c, 3 hours of reference single points and an estimated 1 to 2 hours of CREST (not yet measured on this machine). That is 6 to 7 hours per molecule, or about 45 days for the pilot and 150 arm-B molecules with one molecule at a time. The pilot replaces these estimates with measurements.

**Order:**
1. Freeze.
2. Run the pilot and fix any pipeline problems; such fixes are recorded as deviations if they touch frozen files. Set N for arm B from the pilot's measured cost (section 3).
3. Run arm B in the frozen order.
4. Run `analyze.py` once on the finished arm B.
5. If the budget allows: arm A, then the optional E5 calculations.

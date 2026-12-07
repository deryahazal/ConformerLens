# Error budget of conformer-averaged dipole moments: full benchmark analysis

*26 November 2026 · Data: Folmsbee & Hutchison conformer benchmark [1], commit `0109c8e` ([MIT license](../examples/UPSTREAM-LICENSE.txt)) · No new quantum-chemical calculations, apart from a spot check of the upstream dipole files ([dipole_level_check.md](dipole_level_check.md)).*

## Summary

Across 611 neutral molecules and 6,047 conformers, this analysis measures three error sources in the per-molecule mean dipole magnitude ⟨|μ|⟩ separately: **conformer choice**, **energy method** and **dipole method**.

1. **Conformer choice is a heavy-tailed error.** Reporting only the lowest-energy conformer at the reference level (DLPNO-CCSD(T)) misses the ensemble mean by more than 0.5 D for **11.3%** of molecules [8.8–13.9%]. The error exceeds 1 D for 3.3% of molecules and reaches 2.5 D at worst.
2. **Averaging with weights from a cheaper method beats picking the CCSD(T) minimum.** A Boltzmann average with B3LYP-D3BJ/def2-TZVP energies exceeds 0.5 D error for only **2.1%** of molecules [1.0–3.4%]. That is about five times fewer than the CCSD(T) single conformer. With GFN2-xTB or ANI weights the rate is 9–13%, on par with the CCSD(T) single conformer.
3. **Force-field weights are no better than no weights at all.** MMFF94 gives 16.2%, GAFF 15.4% and UFF 22.9%. A plain unweighted mean gives 17.2%. The force-field energies are single points at DFT geometries, without force-field relaxation, and 57 molecules have MMFF94 energy spans above 50 kcal/mol. Without those 57 molecules, MMFF94 weights give 14.3% and the unweighted mean 15.3%, so the conclusion holds.
4. **The dipole method adds a small offset shared by all conformers.** DFT dipoles differ from the correlated dipoles of the DLPNO jobs by a median of 0.14–0.23 D but almost never by more than 1 D (≤0.9% of molecules). The Hartree–Fock dipoles printed by the MP2 jobs deviate clearly, with a median of 0.41 D (see [dipole_level_check.md](dipole_level_check.md) for what the upstream dipole files contain).
5. **A cheap screen predicts which molecules are at risk.** The best screen is ConformerLens's **critical energy error**: the smallest per-conformer energy error that can move the mean by 0.5 D, computed with GFN2 energies and B97-3c dipoles.
   - It separates the at-risk molecules with **AUC 0.88** [0.85–0.91]. That is 0.075 [0.023–0.136] better than the "single conformer minus mean" score (AUC 0.81).
   - Flagging the 30% most fragile molecules catches 84% of those at risk.
   - For 49% of the molecules no energy error can move the mean by 0.5 D, and not one of the 69 at-risk molecules is among them. In this dataset, the screen could set half of the work aside without missing any. This is an observation, not a guarantee: the label uses other dipoles and another mean than the screen.
   - With a free Gasteiger dipole proxy instead of B97-3c, AUC drops to 0.73.
6. **The difference between ⟨|μ|⟩ and √⟨μ²⟩ is negligible here.** The median difference is 0.004 D, and only one molecule exceeds 0.5 D.
7. **The ranking is robust.** The ordering — DFT-weighted average < GFN2-weighted average ≈ CCSD(T) single conformer < force-field weights ≈ unweighted mean — holds at error thresholds of 0.25, 0.5 and 1 D, from 200 to 400 K, and for relative errors.
8. **The 2D structure alone cannot tell which molecules are at risk.** The best single graph descriptor (rotatable bonds) reaches AUC 0.63. A cross-validated logistic model on eight descriptors reaches 0.58, against 0.81–0.88 for the conformer-aware ConformerLens scores.

**The demo molecule CNBPCT with all 10 conformers:** ⟨|μ|⟩ is **4.37 D** with DLPNO-CCSD(T) weights, 7.94 D with B3LYP weights and 8.08 D with GFN2 weights. The true CCSD(T) minimum is **rmsd29**. The original two-conformer demo pointed in the right direction, but this molecule sits in the extreme tail of the data.

## Data and method

- **Source.** According to the paper, the molecules come from the Ebejer set (CSD and PDB ligands) and the Astex Diverse Set. Conformers were generated with Open Babel, up to 10 per molecule were kept by the lowest PM7 heat of formation, and these were optimized with B3LYP-D3BJ/def2-SVP. Every other method is a single point at these geometries.
  - Energies come from `data-final.csv`: 19 methods, given as atomization energies, heats of formation or force-field energies. Only relative energies within a molecule are used. Per-molecule offsets, such as the shifted atomic references of the upstream PBEh-3c column, cancel.
  - Dipole magnitudes come from the `dipoles/` folder: B3LYP, PBE, ωB97X, B97-3c, PBEh-3c, MP2 and DLPNO. The "MP2" file holds the SCF (Hartree–Fock/cc-pVTZ) dipoles of the MP2 jobs. The "DLPNO" file holds correlated dipoles whose density level is not documented upstream ([dipole_level_check.md](dipole_level_check.md)).
- **Scope.** Neutral molecules only; for ions the dipole depends on the coordinate origin, so they are excluded. 611 molecules have at least 2 conformers with both a DLPNO energy and a B3LYP dipole, with a median of 10. They are a subset of the paper's 681 molecules, which include charged ones.
- **Weights.** wᵢ ∝ exp(−ΔEᵢ/RT) at T = 298.15 K, using electronic energies without thermal or entropic corrections. This matches ConformerLens's `--electronic` sensitivity model.
- **Main reference.** DLPNO-CCSD(T)/cc-pVTZ energies with B3LYP-D3BJ/def2-TZVP dipoles. The error budget (Figure 2) uses a second reference: DLPNO energies with the dipoles of the DLPNO jobs, for 340 molecules.
- **Method names** follow the paper, which calls its range-separated hybrid ωB97X-D3 (its ORCA inputs read `wB97x d3`).
- **Statistics.** All intervals are bootstrap intervals over molecules: 1,000 resamples, seed 2026, 95% percentile interval.

### Dipole-to-conformer mapping and its validation

The upstream dipole files carry no conformer IDs. They were written by a shell loop, and jobs without a value were merged into the next line. A parser that treats every folder name as one conformer slot assigns each dipole by its position in the same method's energy file ([build_table.py](build_table.py)). The mapping was checked in three ways ([validate_mapping.py](validate_mapping.py), [results/validation.txt](results/validation.txt)):

1. **Independent check from the geometry.** A dipole was computed for each conformer from its own `.mol` file with RDKit Gasteiger charges. Its median within-molecule Spearman correlation with the mapped B3LYP dipoles is **0.68**, against 0.00 for shuffled labels (284 molecules). Among all cyclic shifts of the mapping, the one used is the best match in 186 of the 284 molecules. The Gasteiger proxy is crude, so this check supports the mapping as a whole, not every single molecule. Spot checks with ORCA reproduce the mapped B3LYP dipoles of two CNBPCT conformers within 0.003 D ([dipole_level_check.md](dipole_level_check.md)).
2. **Agreement between methods.** The dipoles of five DFT methods follow B3LYP conformer by conformer: median Spearman 1.00, and no conformer differs by more than 1 D.
3. **Shift filter.** Where another ordering matched B3LYP clearly better, the secondary dipole method was dropped for that molecule. This removed 24 molecules for DLPNO and 1 for MP2.

Every energy column orders conformers in the same direction as DLPNO. The within-molecule median Spearman ranges from +0.14 (the PM7 total-energy column, which is not used; +0.33 for the PM7 heat of formation used in Figure 1) to +0.95 (MP2); all are positive. The force-field columns, whose sign convention is unambiguous, also correlate positively, which anchors the sign of every atomization-energy column.

## Results

### Figure 1: Method ladder

![Method ladder](results/figures/fig1_method_ladder.png)

| Energy method (B3LYP dipoles fixed) | n | Ensemble mean off by >0.5 D, % [95% CI] | Single conformer off by >0.5 D, % |
|---|---:|---:|---:|
| ωB97X-D3/def2-TZVP | 607 | 1.5 [0.7–2.5] | 11.2 |
| RI-MP2/cc-pVTZ | 599 | 1.8 [0.8–3.0] | 11.3 |
| B3LYP-D3BJ/def2-TZVP | 611 | 2.1 [1.0–3.4] | 11.5 |
| PBE-D3BJ/def2-TZVP | 611 | 2.9 [1.6–4.3] | 11.8 |
| B97-3c | 610 | 3.9 [2.5–5.7] | 11.8 |
| PBE-D3BJ/def2-SVP | 611 | 4.4 [2.8–6.1] | 13.3 |
| B3LYP-D3BJ/def2-SVP | 611 | 4.8 [3.1–6.6] | 13.3 |
| PBEh-3c | 611 | 5.2 [3.6–7.0] | 13.4 |
| ANI-1ccx | 277 | 9.4 [6.1–13.0] | 14.4 |
| GFN2-xTB | 611 | 9.7 [7.5–11.9] | 16.2 |
| ANI-1x | 277 | 9.8 [6.1–13.0] | 14.1 |
| GFN1-xTB | 611 | 10.2 [7.9–12.4] | 15.9 |
| ANI-2x | 561 | 12.5 [9.8–15.0] | 16.6 |
| GFN0-xTB | 611 | 14.2 [11.5–16.9] | 21.1 |
| PM7 | 611 | 15.1 [12.1–18.0] | 22.1 |
| GAFF | 611 | 15.4 [12.6–18.2] | 21.4 |
| MMFF94 | 611 | 16.2 [13.1–18.8] | 19.3 |
| UFF | 611 | 22.9 [19.6–26.4] | 25.4 |
| *For comparison:* single conformer at the DLPNO-CCSD(T) minimum | 611 | **11.3 [8.8–13.9]** | — |
| *For comparison:* unweighted (plain) mean | 611 | 17.2 [14.2–20.3] | — |
| *For comparison:* randomly chosen single conformer, expected error above 0.5 D | 611 | 31.6 [27.5–35.4] | — |

The single-conformer column gives the error of picking each method's own minimum. It barely depends on the method and stays between 11% and 25%. Improving the energy method therefore does little for a single-conformer strategy, while switching to an ensemble average does.

The last comparison row counts molecules whose expected error for a randomly chosen conformer, the mean of |μᵢ − ⟨|μ|⟩| over its conformers, exceeds 0.5 D.

The geometries were optimized with B3LYP-D3BJ/def2-SVP, so the B3LYP and other DFT energies are evaluated near their own minima, while the force fields and semi-empirical methods are not. This favours the DFT rows of the ladder; limitation 3 discusses it. Against DLPNO-CCSD(T), the energy of a conformer above the reference minimum has a mean absolute error of 0.28 kcal/mol with B3LYP-D3BJ/def2-TZVP (3.8% of gaps above 1 kcal/mol), 0.82 kcal/mol with GFN2-xTB and 12.3 kcal/mol with MMFF94 (median 0.60; `summary.json`, `energy_gap_errors`).

### Figure 2: Error budget (reference: DLPNO energies and DLPNO-job dipoles, 340 molecules)

![Error budget](results/figures/fig2_error_budget.png)

| Error source | Median, D | >0.5 D, % [95% CI] | >1 D, % |
|---|---:|---:|---:|
| Conformer choice (minimum only) | 0.071 | 10.9 [7.6–14.1] | 4.4 |
| Energy method: B3LYP weights | 0.009 | 2.1 [0.9–3.5] | 0.3 |
| Energy method: B97-3c weights | 0.011 | 3.2 [1.5–5.0] | 1.2 |
| Energy method: GFN2-xTB weights | 0.018 | 5.6 [3.2–8.2] | 1.5 |
| Energy method: MMFF94 weights | 0.036 | 12.7 [9.4–16.5] | 5.0 |
| Dipole method: B3LYP | 0.160 | 6.5 [3.8–9.4] | 0.3 |
| Dipole method: ωB97X | 0.191 | 5.0 [2.7–7.7] | 0.0 |
| Dipole method: B97-3c | 0.171 | 7.4 [4.7–10.3] | 0.9 |
| Dipole method: HF/cc-pVTZ (SCF dipole of the MP2 jobs) | 0.412 | 44.0 [38.9–48.7] | 6.8 |
| Fully cheap ensemble (GFN2 energies + B97-3c dipoles) | 0.181 | 13.9 [10.3–17.7] | 2.6 |

**Interpretation:** The dipole method is the largest error source at the median. It is a systematic offset that moves all conformers in the same direction and almost never exceeds 1 D. Conformer choice is small at the median but produces most of the large errors (>1 D).

### Figure 3: Cheap screen — which molecules need an ensemble?

![Screening](results/figures/fig3_screening.png)

A molecule is "at risk" when its single-conformer error at the reference level exceeds 0.5 D (69 of 611 molecules, 11.3%).

| Screening score (no reference information used) | AUC [95% CI] | Caught when top 10% flagged | Top 20% | Top 30% |
|---|---:|---:|---:|---:|
| **Critical energy error** (tolerance 0.5 D): GFN2 energies + B97-3c dipoles | **0.88 [0.85–0.91]** | 42% | 64% | **84%** |
| Critical energy error (tolerance 0.5 D): GFN2 energies + Gasteiger dipoles | 0.73 [0.67–0.79] | 30% | 46% | 68% |
| Single − mean score: GFN2 energies + B97-3c dipoles | 0.81 [0.74–0.87] | 42% | 65% | 78% |
| Single − mean score: GFN2 energies + Gasteiger dipoles | 0.73 [0.66–0.80] | 32% | 49% | 61% |
| Gasteiger dipole range only | 0.72 [0.66–0.77] | 12% | 35% | 61% |
| ConformerLens score: MMFF energies + Gasteiger dipoles | 0.63 [0.55–0.71] | 20% | 38% | 46% |
| Number of GFN2 conformers within 1 kcal/mol only | 0.39 [0.33–0.45] | 5% | 11% | 16% |

Recall values count molecules tied with the score at the cut-off proportionally, which is the expected value under random tie-breaking. This matters only for the integer-valued last score.

The number of low-energy conformers on its own does not indicate risk; its AUC is below 0.5. The signal comes from combining how much the dipole varies across conformers with the energy weights, which is what both ConformerLens scores do.

**The critical energy error is the better screen.** It asks how small an error in the cheap relative energies, applied to each conformer independently (up to ±ε), could move the mean by the tolerance. The measure is introduced in this work. Related work treats conformational-energy uncertainty in ensemble-averaged chiroptical spectra [5]. It is computed exactly by the package's `critical_energy_error` (see [docs/USAGE.md](../docs/USAGE.md); in the command-line tool, `--screen --tolerance 0.5 --rank-by critical`). Each conformer energy may move by ε on its own, so a gap between two conformers may change by up to 2ε. The analysis calls the package itself ([analysis.py](analysis.py), section I; per-molecule values in [screening_critical.csv](results/screening_critical.csv)). Against the "single − mean" score on the same 610 molecules:

| At-risk definition | Critical energy error, AUC [95% CI] | Single − mean, AUC | Difference [paired 95% CI] | Caught at top 30% |
|---|---:|---:|---:|---:|
| Single-conformer error > 0.5 D (69 molecules) | 0.88 [0.85–0.91] | 0.81 | +0.075 [+0.023, +0.136] | 84% |
| Ensemble with GFN2 weights off by > 0.5 D (59 molecules) | 0.90 [0.86–0.93] | 0.77 | +0.133 [+0.084, +0.191] | 88% |

- **Reachability worked as a negative filter here.** For 301 of 610 molecules (49%), every cheap dipole lies within 0.5 D of the cheap mean, so no energy error can move the cheap mean that far. The reference label is defined with other dipoles and another mean, so this is not a logical guarantee. None of the 69 molecules at risk of single-conformer error, and none of the 59 at risk under GFN2 weights, is among them. Ranking the remaining half catches every at-risk molecule by the time 49% are flagged (Figure 3, dotted line).
- **The tolerance should match the decision threshold.** Using 0.25 D or 1.0 D instead of 0.5 D gives AUC 0.88 and 0.80 for the single-conformer label. The tolerance used here was set equal to the 0.5 D label threshold before looking at the results, not tuned.
- **Cheap dipoles matter.** With free Gasteiger dipoles, the critical energy error is no better than the simpler score (AUC 0.73). The gain needs dipoles from an electronic-structure method, even a cheap one such as B97-3c.
- **Example.** omegapdb_1is0 has a single-conformer error of 1.52 D. The "single − mean" score barely ranks it (0.03 D), but its critical energy error is 0.32 kcal/mol, among the most fragile 5%.

The bootstrap intervals in this subsection use their own generator (seed 2028), so no earlier number changed.

### Robustness checks

All checks use the main reference (DLPNO-CCSD(T) energies, B3LYP dipoles). The bootstrap here draws from a separate generator (seed 2027), so none of the numbers above changed.

**Error threshold** (298.15 K, 611 molecules; share of molecules above the threshold, % [95% CI]):

| Strategy | >0.25 D | >0.5 D | >1 D |
|---|---:|---:|---:|
| Single conformer at the DLPNO-CCSD(T) minimum | 21.9 [19.0–25.2] | 11.3 [8.8–13.9] | 3.3 [2.0–4.8] |
| Ensemble, B3LYP weights | 5.2 [3.6–7.2] | 2.1 [1.0–3.4] | 0.2 [0.0–0.5] |
| Ensemble, GFN2-xTB weights | 16.2 [13.4–19.1] | 9.7 [7.4–12.1] | 3.6 [2.1–5.2] |
| Ensemble, MMFF94 weights | 25.4 [21.9–28.8] | 16.2 [13.4–19.1] | 8.3 [6.4–10.5] |
| Unweighted mean | 27.8 [24.2–31.3] | 17.2 [14.1–20.1] | 8.0 [5.9–10.2] |

**Temperature** (share of molecules above 0.5 D, %; reference and strategy evaluated at the same temperature):

| Strategy | 200 K | 250 K | 298.15 K | 350 K | 400 K |
|---|---:|---:|---:|---:|---:|
| Single conformer at the DLPNO-CCSD(T) minimum | 8.5 | 11.0 | 11.3 | 12.9 | 13.9 |
| Ensemble, B3LYP weights | 2.6 | 2.1 | 2.1 | 1.6 | 1.5 |
| Ensemble, GFN2-xTB weights | 10.8 | 10.2 | 9.7 | 9.7 | 9.5 |
| Ensemble, MMFF94 weights | 16.5 | 16.4 | 16.2 | 15.9 | 15.7 |
| Unweighted mean | 19.3 | 18.0 | 17.2 | 15.2 | 14.7 |

The single-conformer error grows with temperature as the ensemble spreads, while weighted averages are nearly temperature-independent.

**Relative error** (592 molecules with a reference mean ≥ 1 D; % [95% CI]):

| Strategy | >10% | >25% |
|---|---:|---:|
| Single conformer at the DLPNO-CCSD(T) minimum | 16.6 [13.7–19.8] | 5.2 [3.5–7.1] |
| Ensemble, B3LYP weights | 3.0 [1.8–4.6] | 0.3 [0.0–0.8] |
| Ensemble, GFN2-xTB weights | 12.5 [10.0–15.4] | 4.4 [2.7–6.1] |
| Ensemble, MMFF94 weights | 20.3 [17.2–23.5] | 10.6 [8.3–13.3] |
| Unweighted mean | 22.0 [18.8–25.2] | 7.9 [5.9–10.3] |

### Screening from the 2D structure alone

Can at-risk molecules be recognized before any conformer search? Eight graph descriptors were computed with RDKit from each molecule's bond table ([descriptors_2d.py](descriptors_2d.py)), and the same at-risk label as above was used (69 of 611).

| Descriptor | AUC |
|---|---:|
| Rotatable bonds | 0.63 |
| Fraction of sp³ carbons | 0.60 |
| H-bond donors | 0.60 |
| Topological polar surface area | 0.56 |
| Heavy atoms | 0.53 |
| N + O count | 0.53 |
| H-bond acceptors | 0.52 |
| Rings | 0.45 |
| Logistic regression on all eight (5-fold CV, 20 seeds) | 0.58 (0.55–0.62) |

Graph-level flexibility and polarity carry little signal. Recognizing which molecules need an ensemble requires conformer-level information, even if only cheap (GFN2 energies with B97-3c dipoles reach AUC 0.88 with the critical energy error).

## Assessment against the pre-set criterion

The criterion set before the full analysis: does a cheap screen catch at-risk molecules with roughly ≥80% recall?

- **The criterion is met by the critical energy error.** Flagging 30% of molecules catches 84% of those at risk (88% for the GFN2-ensemble risk). Flagging the 51% whose mean can move by 0.5 D at all catches every one of them. The first score, "single − mean", stayed just below the criterion (78% at 30%). The improvement is significant in a paired bootstrap (ΔAUC +0.075 [+0.023, +0.136]).
- **Practical consequence.** Before any expensive calculation, the critical energy error from GFN2 energies and cheap dipoles identifies the half of the molecules that need no ensemble treatment and ranks the most fragile ones first.
- **Caveat.** The criterion was met by a score added after the first assessment. It is pre-specified now, but its performance should be confirmed on an independent set (for example the CREST ensembles in the next steps) before it is claimed as general.
- **Figure 1 remains the clearest single result.** A DFT-weighted average produces about five times fewer large errors than the CCSD(T) single conformer, and force-field weights are no better than an unweighted mean.

**Status.** These findings are preliminary until limitations 1 and 2 below are addressed. A prospective test on new molecules with CREST conformer ensembles is pre-registered in [validation/](../validation/).

## Limitations

1. **Ensembles are truncated and preselected.** Each molecule has at most 10 conformers, the lowest by PM7 heat of formation among Open Babel conformers, rather than the result of a systematic search. For 61% of molecules all conformers lie within 2 kcal/mol (median energy span 1.45 kcal/mol). With larger ensembles from a systematic search the single-conformer error is probably **larger**, so the findings are likely conservative, but this needs to be shown.
2. **Electronic energies, not free energies.** All calculations are gas phase. ZPE and entropy corrections, especially from low-frequency modes, can change the weights.
3. **All methods are single points at the B3LYP-D3BJ/def2-SVP geometries.** The effect depends on the method. DFT energies are evaluated near their own minima, which favours them. GFN2-xTB gets accurate geometries it would not produce itself, which also flatters it. Force fields are evaluated without relaxation, at geometries that are not their minima, which penalizes them and produces some very large gaps (57 molecules with MMFF94 spans above 50 kcal/mol).
4. **No experimental comparison.** Errors are measured against a computed reference.

## Next steps

1. **CREST ensembles on new molecules.** A pre-registered test with CREST/GFN2-xTB ensembles ([validation/](../validation/), draft) addresses limitation 1 and checks the critical-energy-error screen on independent data.
2. **Free energies and solvent.** GFN2 thermal corrections (mRRHO) and an implicit solvent model on the same molecules address limitation 2.
3. **Link to experiment (optional).** A small comparison on 15–20 flexible molecules with known experimental gas-phase dipoles, for example from CCCBDB.

## References

1. D. L. Folmsbee, G. R. Hutchison, Assessing conformer energies using electronic structure and machine learning methods, *Int. J. Quantum Chem.* **121**, e26381 (2021; online 2020). doi:10.1002/qua.26381
2. P. Pracht, F. Bohle, S. Grimme, Automated exploration of the low-energy chemical space with fast quantum chemical methods, *Phys. Chem. Chem. Phys.* **22**, 7169 (2020). doi:10.1039/C9CP06869D
3. S. Grimme et al., Efficient quantum chemical calculation of structure ensembles and free energies for nonrigid molecules, *J. Phys. Chem. A* **125**, 4039 (2021). doi:10.1021/acs.jpca.1c00971
4. C. Bannwarth, S. Ehlert, S. Grimme, GFN2-xTB: an accurate and broadly parametrized self-consistent tight-binding quantum chemical method with multipole electrostatics and density-dependent dispersion contributions, *J. Chem. Theory Comput.* **15**, 1652 (2019). doi:10.1021/acs.jctc.8b01176
5. G. Marton et al., An artificial intelligence approach for tackling conformational energy uncertainties in chiroptical spectroscopies, *Angew. Chem. Int. Ed.* **62**, e202307053 (2023). doi:10.1002/anie.202307053
6. J. G. Brandenburg, C. Bannwarth, A. Hansen, S. Grimme, B97-3c: a revised low-cost variant of the B97-D density functional method, *J. Chem. Phys.* **148**, 064104 (2018). doi:10.1063/1.5012601

## Reproducing

From the repository root:

```powershell
py -3.13 -m pip install -r benchmark/requirements.txt
git clone https://github.com/ghutchis/conformer-benchmark.git benchmark/data/upstream
git -C benchmark/data/upstream checkout 0109c8ec7cff3c10d3617ed65392fffc81492755
py -3.13 -I benchmark/build_table.py benchmark/data/upstream benchmark/results
py -3.13 -I benchmark/validate_mapping.py benchmark/data/upstream benchmark/results
py -3.13 -I benchmark/descriptors_2d.py benchmark/data/upstream benchmark/results
py -3.13 -I benchmark/analysis.py benchmark/results
py -3.13 -I benchmark/figures.py benchmark/results
py -3.13 -I benchmark/make_examples.py benchmark/data/upstream benchmark/results examples
```

The last command regenerates the package's example files (`examples/`) from the same data.

`analysis.py` imports the `conformerlens` package from the repository root for section I, so it uses exactly the code that ConformerLens users run.

To check the published numbers without the upstream data, RDKit or matplotlib (CI runs this on every push):

```powershell
py -3.13 -I benchmark/check_summary.py benchmark/results
```

Requirements: Python 3.13 with the packages in [requirements.txt](requirements.txt) (numpy, pandas, scipy, scikit-learn, matplotlib, RDKit). The published results were produced with Python 3.13.5, numpy 2.4.1, pandas 2.3.3, scipy 1.17.0, scikit-learn 1.9.0, matplotlib 3.10.8 and RDKit 2026.03.1; `check_summary.py` also reproduces them with numpy 2.5.5, pandas 3.1.1 and scikit-learn 1.9.1. The raw upstream data (~220 MB) lives under `benchmark/data/` and is not under version control. Generated tables are in `benchmark/results/`: conformer level for the neutral molecules in [conformers_neutral_with_proxy.csv](results/conformers_neutral_with_proxy.csv) (the full table `conformers.csv`, which also lists charged molecules, is rebuilt by `build_table.py` and not stored), molecule level in [per_molecule.csv](results/per_molecule.csv), and every number in [summary.json](results/summary.json).

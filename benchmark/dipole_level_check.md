# What the upstream dipole files contain: a spot check

*7 December 2026 · ORCA 6.1.1 on one laptop (Windows, 6 MPI processes)*

The upstream repository has no molecule-level ORCA inputs or outputs. Its atom inputs are:
- MP2 jobs: `! RI-MP2 RIJCOSX cc-pVTZ cc-pVTZ/C def2/J TIGHTSCF`
- DLPNO jobs: `! DLPNO-CCSD(T) cc-pVTZ cc-pVTZ/C cc-pVTZ/JK RIJCOSX TightSCF`

Neither asks for a correlated density. To find out what `dipoles/mp2-dipole.txt` and `dipoles/dlpno-dipole.txt` hold, two conformers of `omegacsd_CNBPCT` were recomputed. The geometries are the upstream B3LYP-D3BJ/def2-SVP structures in [`examples/geometries/`](../examples/geometries/).

## Inputs

Every input also contained `%pal nprocs 6 end`, `%maxcore 2000` and `* xyzfile 0 1 <conformer>.xyz`.

| Calculation | Keywords |
|---|---|
| B3LYP (control) | `! B3LYP D3BJ def2-TZVP def2/J RIJCOSX TightSCF` |
| Hartree–Fock | `! HF cc-pVTZ def2/J RIJCOSX TightSCF` |
| MP2, unrelaxed and relaxed densities | `! RI-MP2 cc-pVTZ cc-pVTZ/C def2/J RIJCOSX TightSCF` with `%mp2 Density relaxed end` |

`def2/J` replaces `cc-pVTZ/JK` because ORCA 6.1.1 found no auxiliary basis for Br in `cc-pVTZ/JK`; the auxiliary basis does not change a dipole moment noticeably.

## Results (debye)

| Conformer | Upstream B3LYP | B3LYP, this check | Upstream `mp2-dipole.txt` | HF/cc-pVTZ | MP2, unrelaxed density | MP2, relaxed density | Upstream `dlpno-dipole.txt` |
|---|---:|---:|---:|---:|---:|---:|---:|
| rmsd92 | 9.782 | 9.779 | 10.841 | 10.817 | 10.592 | 9.519 | 9.536 |
| rmsd45 | 1.415 | 1.413 | 1.372 | 1.358 | – | – | 1.337 |

## Conclusions

- **The setup reproduces the upstream data.** The B3LYP dipoles agree within 0.003 D, which also confirms the dipole-to-conformer mapping for these two conformers.
- **`mp2-dipole.txt` holds Hartree–Fock dipoles.** HF/cc-pVTZ agrees within 0.03 D; the remaining difference fits the change from ORCA 4.0 to 6.1 and of the auxiliary basis. A real MP2 dipole (relaxed density) is 1.3 D smaller for rmsd92. The MP2 job's own output says that properties use the SCF density unless a correlated density is requested. In this repository the file is therefore labelled "HF/cc-pVTZ (SCF dipole of the MP2 jobs)". The MP2 *energies* are genuine RI-MP2/cc-pVTZ energies.
- **`dlpno-dipole.txt` holds correlated dipoles.** They are clearly not Hartree–Fock values, and for rmsd92 they agree within 0.02 D with the relaxed MP2 dipole. Which density produced them is not documented upstream and could not be determined here. A DLPNO-CCSD unrelaxed-density run (`%mdci Density Unrelaxed end`) ran out of memory on 16 GB in three attempts: TightPNO with 6 × 2 GB, TightPNO with 3 × 4.5 GB, and NormalPNO with 2 × 6.5 GB. In this repository they are called "dipoles of the DLPNO jobs".

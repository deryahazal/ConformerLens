# Prospective validation

This folder holds the (draft, not yet frozen) pre-registered test of the critical-energy-error screen on new molecules with complete CREST ensembles. Read [PREREGISTRATION.md](PREREGISTRATION.md) first: it states the hypotheses, the decision rules and the freezing procedure. All settings are in [protocol.json](protocol.json).

| File | Role |
|---|---|
| `select_molecules.py` | Selects arm B and the pilot from the wwPDB Chemical Component Dictionary, and arm A from the benchmark (RDKit) |
| `selection/` | The selected molecules (`arm_A.csv`, `arm_B.csv`, `pilot.csv`) and the source record (`arm_B_source.json`) |
| `pipeline/prepare.py` | One folder per molecule with an RDKit start structure (RDKit) |
| `pipeline/run_molecule.sh` | CREST → xtb → ORCA stages for one molecule; restartable |
| `pipeline/submit_slurm.sh` | SLURM array template |
| `pipeline/stages.py` | Splitting, window selection, ORCA inputs and a status table (called by the shell script) |
| `collect.py` | Gathers the results of one selection into one JSON file |
| `analyze.py` | The frozen analysis: verdicts for H1–H3 and the exploratory results |
| `freeze.py` | Records or checks the SHA-256 of every frozen file |
| `power.py` | Simulated power of H1 for different arm-B sizes (numpy; planning only, not frozen) |
| `DEVIATIONS.md` | Log of changes made after freezing |

The analysis, collection and stage code need only the Python standard library and this repository's `conformerlens` package. They are tested end to end on synthetic output in `tests/test_validation.py`.

## Steps

On Windows, use `py` for the selection, preparation and analysis steps. CREST, xtb and ORCA run under Linux or WSL, where the pipeline uses `python3`. Set `PYTHON` to change that.

1. **Review the pre-registration, then freeze it** (section 9): change its status line, run `py -3.13 -I validation/freeze.py`, commit, and optionally register the files on OSF.
2. **Prepare the pilot:**
   ```powershell
   py -3.13 -I validation/pipeline/prepare.py validation/selection/pilot.csv work
   ```
3. **Run the pilot** (Linux or WSL, with crest, xtb and ORCA installed, and `ORCA` set to the full path of the orca binary):
   ```bash
   bash validation/pipeline/run_molecule.sh work/P001 8
   python3 validation/pipeline/stages.py status work
   ```
   On a cluster, use `sbatch --array=1-$(wc -l < work/molecules.txt) validation/pipeline/submit_slurm.sh work`. Fix pipeline problems now. Any change to a frozen file goes into `DEVIATIONS.md`. Use the pilot's median time per molecule to set the arm-B size N with the budget rule in section 3, and record N in `DEVIATIONS.md`.
4. **Prepare and run arm B in the frozen order** (the first N molecules). Arm A is optional and runs afterwards, if the budget allows:
   ```powershell
   py -3.13 -I validation/pipeline/prepare.py validation/selection/arm_B.csv work
   ```
5. **Analyse once, after arm B is finished:**
   ```powershell
   py -3.13 -I validation/freeze.py --check
   ```
   ```powershell
   py -3.13 -I validation/collect.py work validation/selection/arm_B.csv collected_arm_B.json
   ```
   ```powershell
   py -3.13 -I validation/analyze.py collected_arm_B.json results_arm_B
   ```
   Arm A uses the same two commands with `arm_A.csv` and `--descriptive` added to the analysis.

## Not yet tested against real runs

The pipeline was written from the documented command-line interfaces of CREST, xtb and ORCA. Its parsers are tested on real output:
- the xtb dipole parser on real xtb 6.5.1 and 6.7.1 output;
- the ORCA parser on the line formats of the benchmark's ORCA results.

The shell driver itself, the ORCA input keywords and the optional mRRHO parsing have not been run against the real programs. That is what the pilot is for.

#!/usr/bin/env bash
# SLURM array template: one task per prepared molecule folder listed in <work_dir>/molecules.txt.
#   sbatch --array=1-$(wc -l < work/molecules.txt) validation/pipeline/submit_slurm.sh work
# Adjust partition, time and module lines to your cluster.
#SBATCH --job-name=clens-val
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=3500M
#SBATCH --time=48:00:00
#SBATCH --output=%x-%A_%a.log
set -euo pipefail
WORK="$1"
# module load crest xtb orca        # site specific
MOL="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$WORK/molecules.txt")"
bash "$(dirname "$0")/run_molecule.sh" "$WORK/$MOL" "${SLURM_CPUS_PER_TASK}" 3000

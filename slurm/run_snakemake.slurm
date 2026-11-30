#!/usr/bin/env bash
# Snakemake controller job: low resources, long wall time. It only submits and
# watches the real jobs, so it costs almost nothing in credits.
#
# Submit from the repo root, e.g.:
#   sbatch --clusters=wice slurm/run_snakemake.slurm            # Phase 0 (downloads, downsampling)
#   sbatch --clusters=wice slurm/run_snakemake.slurm -n         # dry run only
#
#SBATCH --job-name=hvt-controller
#SBATCH --account=lp_edu_large_omics
#SBATCH --partition=batch_long
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/controller-%j.out

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
mkdir -p logs

# Environment with snakemake + slurm executor plugin (created once, see README).
source "${VSC_DATA}/miniforge3/bin/activate" snakemake

snakemake --profile profiles/vsc --conda-prefix "${VSC_DATA}/conda-envs/hvt" "$@"

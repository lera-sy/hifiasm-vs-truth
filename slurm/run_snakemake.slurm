#!/usr/bin/env bash
# Snakemake controller job: low resources, long wall time. It only submits and
# watches the real jobs, so it costs almost nothing in credits.
#
# Submit from the repo root, e.g.:
#   sbatch --clusters=wice slurm/run_snakemake.slurm            # Phase 0 (downloads, downsampling)
#   sbatch --clusters=wice slurm/run_snakemake.slurm -n         # dry run only
#
#SBATCH --job-name=hvt-controller
#SBATCH --account=YOUR_SLURM_ACCOUNT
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
source ~/miniconda3/etc/profile.d/conda.sh
eval "$(conda shell.bash hook)"
conda activate "${VSC_DATA}/conda-envs/snakemake" 2>/dev/null || conda activate snakemake
export PATH="$HOME/miniconda3/condabin:$PATH"

export SLURM_CLUSTERS="${SLURM_CLUSTER_NAME}"

snakemake --profile profiles/vsc --conda-prefix "${VSC_DATA}/conda-envs/hvt" "$@"




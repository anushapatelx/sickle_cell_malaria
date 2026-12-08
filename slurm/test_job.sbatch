#!/bin/bash
#SBATCH --job-name=sickle_test
#SBATCH --account=compfor203f26s001_class
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Small test job: run the unit tests, then a tiny sweep, to check that
# everything works and to estimate resources for the full run (use seff after).
module purge
module load python3.11-anaconda/2024.02
source ~/.bashrc
conda activate sickle_cell_malaria

echo "Job $SLURM_JOB_ID on $(hostname) with $SLURM_CPUS_PER_TASK cores"
python -m pytest -q
python run_sweep.py --replicates 5 --q0-points 11 --prevalences 0.0 0.6 \
    --workers $SLURM_CPUS_PER_TASK --outdir results/test_run

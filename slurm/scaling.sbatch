#!/bin/bash
#SBATCH --job-name=sickle_scale
#SBATCH --account=compfor203f26s001_class
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Same fixed workload every time (default N=10,000, 6500 runs), only the core
# count changes (set with sbatch --cpus-per-task=N). Writes to results/scaling/.
module purge
module load python3.11-anaconda/2024.02
source ~/.bashrc
conda activate sickle_cell_malaria

echo "Job $SLURM_JOB_ID on $(hostname) with $SLURM_CPUS_PER_TASK cores"
python run_sweep.py --workers $SLURM_CPUS_PER_TASK --outdir results/scaling

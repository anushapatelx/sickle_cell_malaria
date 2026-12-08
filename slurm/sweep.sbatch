#!/bin/bash
#SBATCH --job-name=sickle_sweep
#SBATCH --account=compfor203f26s001_class
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Full parameter sweep on ONE node. multiprocessing.Pool uses all the cores
# Slurm gave us ($SLURM_CPUS_PER_TASK). One node is enough because every
# simulation run is independent and tiny in memory; there is no MPI.
# Override cores for the scaling study, e.g.:  sbatch --cpus-per-task=4 slurm/sweep.sbatch
module purge
module load python3.11-anaconda/2024.02
source ~/.bashrc
conda activate sickle_cell_malaria

echo "Job $SLURM_JOB_ID on $(hostname) with $SLURM_CPUS_PER_TASK cores"
python run_sweep.py --pop-size ${POP_SIZE:-50000} --replicates ${REPS:-100} \
    --workers $SLURM_CPUS_PER_TASK --outdir results

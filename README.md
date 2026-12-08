# sickle_cell_malaria

Stochastic simulation of the sickle cell allele (S) under malaria selection,
run as a parameter sweep on the U-M Great Lakes cluster.

**Research question:** What starting frequency of the sickle allele minimizes
total deaths (malaria + sickle cell disease) in a population, and how does that
optimum depend on how common deadly malaria is?

## What the program does
(TODO - write this in your own words: genotypes AA/AS/SS, one generation =
malaria + death + random mating, constant population size, what is swept.)

## Model assumptions (all illustrative, NOT measured data)
| parameter | value | meaning |
|---|---|---|
| malaria_prevalence | 0.0-0.8 (swept) | P(person gets dangerous malaria per generation) |
| malaria_death_AA | 0.20 | P(die \| infected), no S allele |
| malaria_death_AS | 0.02 | carriers: ~90% lower risk |
| malaria_death_SS | 0.20 | no extra protection |
| scd_death_SS | 0.50 | P(SS person dies of the disease) |

## Files
- `sicklesim.py` core model; `run_sweep.py` parallel sweep; `analyze.py` figures/tables
- `tests/test_sicklesim.py` pytest tests (incl. validation against the analytic equilibrium)
- `slurm/` batch scripts; `logs/` .out/.err; `results/` CSVs; `figures/`

## Recreate the environment
```
module load python3.11-anaconda/2024.02   # confirm exact name with: module spider python
conda env create -f environment.yml
conda activate sickle_cell_malaria
```

## Run the tests
```
python -m pytest -q
```

## Submit the jobs (Great Lakes)
```
mkdir -p logs
sbatch slurm/test_job.sbatch            # small test + resource estimate
sbatch slurm/sweep.sbatch               # full run (16 cores)
for c in 1 2 4 8 16; do sbatch --cpus-per-task=$c --job-name=sickle_scale_$c slurm/scaling.sbatch; done
```
Then `seff <jobid>` and `sacct -j <jobid> --format=JobID,JobName,Partition,AllocCPUS,Elapsed,TotalCPU,MaxRSS,State`
and save the output in `logs/`.  Job IDs: (TODO)

## Citations
(TODO: cite any textbook/paper for parameter values, and state how AI
assistance was used, following Lecture 3 guidelines.)

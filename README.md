# sickle_cell_malaria

Stochastic simulation of the sickle cell allele (S) under malaria selection,
run as a parameter sweep on the U-M Great Lakes cluster.

**Research question:** What starting frequency of the sickle allele minimizes
total deaths (malaria + sickle cell disease) in a population, and how does that
optimum depend on how common deadly malaria is?

## What the program does
The program simulates [50,000] people per generation with each person having 0, 1, or 2 sickle alleles. Each generation, each person may get malaria and die, or die of sickle cell disease (SS only). Survivors mate at random to produce the next generation. It sweeps the starting allele frequency (0 to 0.5), malaria prevalence (0 to 0.8), and [100] replicates per setting, for [13,000] runs of [100] generations. It saves genotype counts, malaria cases, deaths by cause, and death rates per generation. Then, itmakes the figures and a table of the allele frequency with the lowest total death rate at each malaria level. That best frequency goes up as malaria gets more common. It also matches the formula for heterozygote advantage, which is what the validation test checks.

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

## AI Assistance

We used Claude during this project.

**What Claude did:**
- Wrote the first version of the simulation code (`sicklesim.py`), the parallel sweep script (`run_sweep.py`), the analysis script (`analyze.py`), the pytest tests, `environment.yml`, and the Slurm scripts.
- Suggested the heterozygote-advantage model and the model parameters. The parameters are illustrative assumptions, not measured data.
- Helped troubleshoot Great Lakes, git, and GitHub problems (file layout, account name, queue limits, token authentication).

**What we did ourselves:**
- Anusha: set up the repo, ran all Great Lakes jobs, pushed results and logs
- Zaina: added .gitignore, ran the pytest log
- Both of us checked the results against our output

**What we checked:** we ran the tests, compared simulated results to the analytic equilibrium, and confirmed the numbers in the overview against our output files.

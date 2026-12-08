"""Sweep starting S-allele frequency (q0) x malaria prevalence x replicates.

Every (q0, prevalence, replicate) run is independent, so this is an
embarrassingly parallel job: we hand runs to a pool of worker processes.

Outputs (in --outdir):
    summary_by_run.csv    one row per simulation run
    trajectories_mean.csv per-generation averages over replicates
    timing.csv            wall time vs number of workers (appended each run)
"""
import argparse
import csv
import os
import time
from dataclasses import replace
from multiprocessing import Pool

import numpy as np
import pandas as pd

from sicklesim import RECORD_COLUMNS, Params, run_simulation


def _one_task(task):
    """Worker: run one simulation and return its summary + full record."""
    q0, prevalence, rep, seed, params = task
    p = replace(params, malaria_prevalence=prevalence)
    rec = run_simulation(q0, p, seed)
    n = p.pop_size
    col = {name: i for i, name in enumerate(RECORD_COLUMNS)}
    summary = {
        "q0": q0,
        "prevalence": prevalence,
        "replicate": rep,
        "death_rate_gen0": rec[0, col["total_deaths"]] / n,
        "mean_death_rate": rec[:, col["total_deaths"]].mean() / n,
        "mean_malaria_death_rate": rec[:, col["malaria_deaths"]].mean() / n,
        "mean_scd_death_rate": rec[:, col["scd_deaths"]].mean() / n,
        "mean_scd_births_frac": rec[:, col["n_SS"]].mean() / n,
        "final_q": rec[-1, col["q"]],
    }
    return (q0, prevalence), summary, rec


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pop-size", type=int, default=10_000)
    ap.add_argument("--generations", type=int, default=100)
    ap.add_argument("--replicates", type=int, default=50)
    ap.add_argument("--q0-points", type=int, default=26,
                    help="number of starting frequencies between 0 and 0.5")
    ap.add_argument("--prevalences", type=float, nargs="+",
                    default=[0.0, 0.2, 0.4, 0.6, 0.8])
    ap.add_argument("--workers", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--outdir", default="results")
    return ap.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    params = Params(pop_size=args.pop_size, n_generations=args.generations)

    q0_grid = np.linspace(0.0, 0.5, args.q0_points)
    combos = [(q0, prev) for prev in args.prevalences for q0 in q0_grid]
    n_tasks = len(combos) * args.replicates
    # One independent random seed per task, reproducible from --seed.
    seeds = np.random.SeedSequence(args.seed).generate_state(n_tasks)
    tasks, k = [], 0
    for q0, prev in combos:
        for rep in range(args.replicates):
            tasks.append((float(q0), float(prev), rep, int(seeds[k]), params))
            k += 1

    print(f"{n_tasks} runs, {args.workers} workers, N={args.pop_size}, "
          f"G={args.generations}", flush=True)
    t0 = time.perf_counter()
    summaries = []
    sums = {}  # (q0, prev) -> running sum of per-generation records
    with Pool(args.workers) as pool:
        for key, summary, rec in pool.imap_unordered(_one_task, tasks, chunksize=8):
            summaries.append(summary)
            sums[key] = sums.get(key, 0) + rec
    wall = time.perf_counter() - t0

    pd.DataFrame(summaries).sort_values(["prevalence", "q0", "replicate"]).to_csv(
        os.path.join(args.outdir, "summary_by_run.csv"), index=False)

    rows = []
    for (q0, prev), total in sorted(sums.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        mean = total / args.replicates
        for g in range(args.generations):
            rows.append({"q0": q0, "prevalence": prev, "generation": g,
                         **dict(zip(RECORD_COLUMNS, mean[g]))})
    pd.DataFrame(rows).to_csv(os.path.join(args.outdir, "trajectories_mean.csv"),
                              index=False)

    timing_path = os.path.join(args.outdir, "timing.csv")
    new_file = not os.path.exists(timing_path)
    with open(timing_path, "a", newline="") as f:
        w = csv.writer(f)
        if new_file:
            w.writerow(["workers", "n_runs", "pop_size", "generations", "wall_seconds"])
        w.writerow([args.workers, n_tasks, args.pop_size, args.generations,
                    f"{wall:.2f}"])
    print(f"Done in {wall:.1f} s", flush=True)


if __name__ == "__main__":
    main()

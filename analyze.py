"""Make figures + a summary table from the sweep outputs in results/."""
import argparse
import os

import matplotlib
matplotlib.use("Agg")  # no display on a cluster node
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from sicklesim import Params, equilibrium_frequency, population_death_rate


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultsdir", default="results")
    ap.add_argument("--figdir", default="figures")
    ap.add_argument("--pop-size", type=int, default=10_000,
                    help="must match the value used in run_sweep.py")
    args = ap.parse_args()
    os.makedirs(args.figdir, exist_ok=True)

    runs = pd.read_csv(os.path.join(args.resultsdir, "summary_by_run.csv"))
    traj = pd.read_csv(os.path.join(args.resultsdir, "trajectories_mean.csv"))
    prevs = sorted(runs["prevalence"].unique())

    # ---- Table: best starting frequency per malaria prevalence --------------
    # "gen0" = death rate before any evolution happens (static burden at q0).
    rows = []
    mean_by_q = runs.groupby(["prevalence", "q0"]).mean(numeric_only=True).reset_index()
    for prev in prevs:
        sub = mean_by_q[mean_by_q["prevalence"] == prev]
        best = sub.loc[sub["death_rate_gen0"].idxmin()]
        params = Params(pop_size=args.pop_size, malaria_prevalence=prev)
        rows.append({
            "prevalence": prev,
            "best_q0_simulated": best["q0"],
            "min_death_rate_simulated": best["death_rate_gen0"],
            "analytic_q_star": equilibrium_frequency(params),
            "analytic_min_death_rate": population_death_rate(
                equilibrium_frequency(params), params),
            "mean_final_q": sub[sub["q0"] > 0]["final_q"].mean(),
        })
    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(args.resultsdir, "best_frequency_table.csv"), index=False)
    print(table.round(4).to_string(index=False))

    # ---- Figure 1: death rate vs starting frequency (static burden) ---------
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for prev in prevs:
        sub = mean_by_q[mean_by_q["prevalence"] == prev]
        line, = ax.plot(sub["q0"], sub["death_rate_gen0"], "o", ms=4,
                        label=f"malaria prevalence {prev:.1f}")
        params = Params(pop_size=args.pop_size, malaria_prevalence=prev)
        qs = np.linspace(0, 0.5, 200)
        ax.plot(qs, [population_death_rate(q, params) for q in qs],
                "-", color=line.get_color(), alpha=0.6)
    ax.set_xlabel("S allele frequency (q)")
    ax.set_ylabel("Deaths per person per generation")
    ax.set_title("Simulation (dots) vs analytic expectation (lines)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(args.figdir, "death_rate_vs_q.png"), dpi=200)
    plt.close(fig)

    # ---- Figure 2: allele frequency trajectories at one prevalence ----------
    prev_show = 0.6 if 0.6 in prevs else prevs[-1]
    sub = traj[traj["prevalence"] == prev_show]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for q0 in sorted(sub["q0"].unique())[::5]:
        s = sub[sub["q0"] == q0]
        ax.plot(s["generation"], s["q"], label=f"start q0={q0:.2f}")
    ax.axhline(equilibrium_frequency(Params(malaria_prevalence=prev_show)),
               color="k", ls="--", label="analytic equilibrium")
    ax.set_xlabel("Generation")
    ax.set_ylabel("S allele frequency")
    ax.set_title(f"All starting points converge (prevalence {prev_show})")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(args.figdir, "allele_trajectories.png"), dpi=200)
    plt.close(fig)

    # ---- Figure 3: where do deaths come from? --------------------------------
    sub = mean_by_q[mean_by_q["prevalence"] == prev_show]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.stackplot(sub["q0"],
                 sub["mean_malaria_death_rate"], sub["mean_scd_death_rate"],
                 labels=["malaria deaths", "sickle cell disease deaths"])
    ax.set_xlabel("Starting S allele frequency (q0)")
    ax.set_ylabel("Mean deaths per person per generation (100 gens)")
    ax.set_title(f"Death causes, prevalence {prev_show}")
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(args.figdir, "death_causes.png"), dpi=200)
    plt.close(fig)

    # ---- Figure 4: parallel scaling (if timing.csv has several core counts) --
    tpath = os.path.join(args.resultsdir, "scaling", "timing.csv")
    if os.path.exists(tpath):
        t = pd.read_csv(tpath)
        t = t.groupby("workers", as_index=False)["wall_seconds"].min()
        if len(t) > 1:
            base = t.loc[t["workers"].idxmin(), "wall_seconds"] * t["workers"].min()
            t["speedup"] = base / t["wall_seconds"]
            t["efficiency"] = t["speedup"] / t["workers"]
            t.to_csv(os.path.join(args.resultsdir, "scaling", "scaling_table.csv"), index=False)
            print(t.round(3).to_string(index=False))
            fig, ax = plt.subplots(figsize=(5.5, 4.5))
            ax.plot(t["workers"], t["speedup"], "o-", label="measured")
            ax.plot(t["workers"], t["workers"], "k--", label="ideal")
            ax.set_xlabel("CPU cores")
            ax.set_ylabel("Speedup")
            ax.legend()
            fig.tight_layout()
            fig.savefig(os.path.join(args.figdir, "scaling.png"), dpi=200)
            plt.close(fig)


if __name__ == "__main__":
    main()

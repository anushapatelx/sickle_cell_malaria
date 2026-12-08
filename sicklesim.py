"""Core model: sickle cell allele (S) vs. malaria over generations.

Each person is stored as a number: how many S alleles they carry.
    0 = AA (no sickle allele, fully malaria-susceptible)
    1 = AS (sickle cell TRAIT, carrier, strongly protected from deadly malaria)
    2 = SS (sickle cell DISEASE, high death rate from the disease itself)

One generation = (1) everyone may catch malaria and may die,
                 (2) survivors mate at random and produce the next generation
                     (population size is held constant at pop_size).

All parameter values are illustrative assumptions, not measured data.
"""
from dataclasses import dataclass

import numpy as np

GENOTYPE_NAMES = ("AA", "AS", "SS")


@dataclass(frozen=True)
class Params:
    pop_size: int = 10_000           # people per generation
    n_generations: int = 100
    malaria_prevalence: float = 0.6  # P(a person gets a dangerous malaria infection)
    malaria_death_AA: float = 0.20   # P(die | infected) with no S allele
    malaria_death_AS: float = 0.02   # carriers: ~90% lower than AA
    malaria_death_SS: float = 0.20   # SS people get no extra protection here
    scd_death_SS: float = 0.50       # P(SS person dies of the disease itself)


def malaria_death_table(params):
    """P(die | infected) for genotype index 0, 1, 2 (index = number of S alleles)."""
    return np.array([params.malaria_death_AA,
                     params.malaria_death_AS,
                     params.malaria_death_SS])


def death_probabilities(params):
    """Total P(death) per generation for AA, AS, SS.

    Survive = (not killed by malaria) AND (not killed by sickle cell disease),
    treated as independent, so death = 1 - survive.
    """
    p = params.malaria_prevalence
    survive_malaria = 1.0 - p * malaria_death_table(params)
    survive_scd = np.array([1.0, 1.0, 1.0 - params.scd_death_SS])
    return 1.0 - survive_malaria * survive_scd


def equilibrium_frequency(params):
    """Analytic equilibrium frequency of S (heterozygote advantage formula).

    With survival (fitness) w_AA, w_AS, w_SS the stable frequency is
        q* = (w_AS - w_AA) / (2 w_AS - w_AA - w_SS)
    It only exists if carriers (AS) survive better than both homozygotes.
    Otherwise selection removes S (returns 0) or fixes S (returns 1).
    """
    w = 1.0 - death_probabilities(params)
    if w[1] <= w[0]:
        return 0.0
    if w[1] <= w[2]:
        return 1.0
    return float((w[1] - w[0]) / (2 * w[1] - w[0] - w[2]))


def population_death_rate(q, params):
    """Expected fraction of the population that dies per generation if the
    S allele has frequency q and mating is random (Hardy-Weinberg genotypes)."""
    d = death_probabilities(params)
    freqs = np.array([(1 - q) ** 2, 2 * q * (1 - q), q ** 2])
    return float(np.sum(freqs * d))


def initial_population(q0, pop_size, rng):
    """Draw each person's two alleles independently: S with probability q0."""
    alleles = rng.random((pop_size, 2)) < q0
    return alleles.sum(axis=1).astype(np.int8)


def apply_selection(genotypes, params, rng):
    """Malaria infection + deaths for one generation.

    Returns (survivors, stats) where stats counts cases and deaths by cause.
    A death is attributed to malaria first; otherwise to sickle cell disease.
    """
    n = genotypes.size
    infected = rng.random(n) < params.malaria_prevalence
    died_malaria = infected & (rng.random(n) < malaria_death_table(params)[genotypes])
    died_scd = (genotypes == 2) & (rng.random(n) < params.scd_death_SS) & ~died_malaria
    survived = ~(died_malaria | died_scd)
    stats = {
        "malaria_cases": int(infected.sum()),
        "malaria_deaths": int(died_malaria.sum()),
        "scd_deaths": int(died_scd.sum()),
    }
    return genotypes[survived], stats


def reproduce(survivors, pop_size, rng):
    """Make pop_size children. Each child picks two random surviving parents;
    each parent passes on S with probability (number of S alleles)/2."""
    if survivors.size < 2:
        raise ValueError("Population collapsed (fewer than 2 survivors).")
    parents = rng.integers(0, survivors.size, size=(pop_size, 2))
    s_alleles = survivors[parents]                      # shape (pop_size, 2)
    passes_S = rng.random((pop_size, 2)) < s_alleles / 2.0
    return passes_S.sum(axis=1).astype(np.int8)


# Columns of the per-generation record returned by run_simulation.
RECORD_COLUMNS = ("n_AA", "n_AS", "n_SS", "q", "malaria_cases",
                  "malaria_deaths", "scd_deaths", "total_deaths")


def run_simulation(q0, params, seed):
    """Run one stochastic simulation. Returns array of shape (n_generations, 8).

    Counts are taken at the start of each generation (at birth), before deaths.
    """
    rng = np.random.default_rng(seed)
    genotypes = initial_population(q0, params.pop_size, rng)
    record = np.zeros((params.n_generations, len(RECORD_COLUMNS)))
    for g in range(params.n_generations):
        counts = np.bincount(genotypes, minlength=3)
        q = (counts[1] + 2 * counts[2]) / (2 * genotypes.size)
        survivors, stats = apply_selection(genotypes, params, rng)
        record[g] = (counts[0], counts[1], counts[2], q,
                     stats["malaria_cases"], stats["malaria_deaths"],
                     stats["scd_deaths"],
                     stats["malaria_deaths"] + stats["scd_deaths"])
        genotypes = reproduce(survivors, params.pop_size, rng)
    return record

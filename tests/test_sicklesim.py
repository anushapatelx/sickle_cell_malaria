import numpy as np
import pytest

from sicklesim import (Params, apply_selection, death_probabilities,
                       equilibrium_frequency, initial_population,
                       population_death_rate, run_simulation)

# Simple numbers that can be checked by hand.
HAND = Params(pop_size=1000, malaria_prevalence=0.5, malaria_death_AA=0.2,
              malaria_death_AS=0.02, malaria_death_SS=0.2, scd_death_SS=0.5)


def test_death_probabilities_by_hand():
    # AA: 1 - (1 - 0.5*0.2)            = 0.10
    # AS: 1 - (1 - 0.5*0.02)           = 0.01
    # SS: 1 - (1 - 0.5*0.2) * (1-0.5)  = 0.55
    np.testing.assert_allclose(death_probabilities(HAND), [0.10, 0.01, 0.55])


def test_equilibrium_frequency_by_hand():
    # w = [0.90, 0.99, 0.45]; q* = (0.99-0.90)/(2*0.99-0.90-0.45) = 0.09/0.63 = 1/7
    assert equilibrium_frequency(HAND) == pytest.approx(1 / 7)


def test_no_malaria_means_no_heterozygote_advantage():
    p = Params(malaria_prevalence=0.0)
    assert equilibrium_frequency(p) == 0.0


def test_initial_population_is_hardy_weinberg():
    rng = np.random.default_rng(0)
    q = 0.2
    g = initial_population(q, 200_000, rng)
    freqs = np.bincount(g, minlength=3) / g.size
    np.testing.assert_allclose(freqs, [(1 - q) ** 2, 2 * q * (1 - q), q ** 2],
                               atol=0.005)


def test_selection_kills_expected_fraction_of_each_genotype():
    rng = np.random.default_rng(1)
    n = 200_000
    expected = death_probabilities(HAND)
    for genotype in (0, 1, 2):
        pop = np.full(n, genotype, dtype=np.int8)
        survivors, _ = apply_selection(pop, HAND, rng)
        observed_death = 1 - survivors.size / n
        assert observed_death == pytest.approx(expected[genotype], abs=0.005)


def test_carriers_survive_better_than_both_homozygotes():
    d = death_probabilities(Params())
    assert d[1] < d[0] < d[2]


def test_deaths_by_cause_add_up():
    rng = np.random.default_rng(2)
    pop = initial_population(0.2, 5000, rng)
    survivors, s = apply_selection(pop, Params(), rng)
    assert s["malaria_deaths"] + s["scd_deaths"] == pop.size - survivors.size


def test_no_selection_keeps_allele_frequency_roughly_constant():
    p = Params(pop_size=100_000, n_generations=10, malaria_prevalence=0.0,
               scd_death_SS=0.0)
    rec = run_simulation(0.2, p, seed=3)
    q = rec[:, 3]
    assert abs(q[-1] - 0.2) < 0.01  # only random drift, tiny at N=100,000


def test_sickle_allele_declines_without_malaria():
    p = Params(pop_size=20_000, n_generations=200, malaria_prevalence=0.0)
    rec = run_simulation(0.2, p, seed=4)
    assert rec[-1, 3] < 0.05


def test_death_rate_formula_matches_simulation_generation_zero():
    q = 0.15
    p = Params(pop_size=200_000, n_generations=1)
    rec = run_simulation(q, p, seed=5)
    simulated = rec[0, 7] / p.pop_size
    assert simulated == pytest.approx(population_death_rate(q, p), abs=0.003)


def test_validation_simulation_converges_to_analytic_equilibrium():
    """Scientific validation: starting far from equilibrium, the simulated
    allele frequency should settle at the analytic value q*."""
    p = Params(pop_size=50_000, n_generations=300)
    q_star = equilibrium_frequency(p)
    for q0 in (0.02, 0.45):
        rec = run_simulation(q0, p, seed=6)
        late_mean = rec[-50:, 3].mean()
        assert late_mean == pytest.approx(q_star, abs=0.01)

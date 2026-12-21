"""Checks for the CoG uncertainty module."""
import numpy as np
import pytest

from aerotools import cog_uncertainty as cu


def two_parts(margin=0.2, tol=0.0):
    return [cu.Component("A", 1.0, (0.1, 0, 0), margin, tol),
            cu.Component("B", 1.0, (-0.1, 0, 0), margin, tol)]


def test_nominal_cog_is_mass_weighted_mean():
    comps = [cu.Component("A", 1.0, (0.3, 0, 0), 0.1), cu.Component("B", 2.0, (0.0, 0.3, 0), 0.1)]
    assert cu.nominal_cog(comps) == pytest.approx([0.1, 0.2, 0.0])


def test_worst_case_hand_calc():
    # A heavy (1.2) and B light (0.8) pushes X to (0.12 - 0.08) / 2 = +0.02 m
    wc = cu.worst_case(two_parts(), "symmetric")
    assert wc["x"][1] == pytest.approx(0.02)
    assert wc["x"][0] == pytest.approx(-0.02)


def test_analytical_matches_monte_carlo():
    comps = two_parts(tol=0.006)
    sig = cu.analytical_sigma(comps)
    mc = cu.monte_carlo(comps, 200_000, seed=3)
    assert mc.std(0) == pytest.approx(sig, rel=0.03)
    assert mc.mean(0) == pytest.approx(cu.nominal_cog(comps), abs=1e-4)


def test_growth_mode_shifts_mean_towards_bigger_growth():
    comps = [cu.Component("A", 1.0, (0.1, 0, 0), 0.20), cu.Component("B", 1.0, (-0.1, 0, 0), 0.05)]
    mean = cu.analytical_mean(comps, "growth")
    mc = cu.monte_carlo(comps, 100_000, "growth", seed=4)
    assert mean[0] > 0
    assert mc.mean(0)[0] == pytest.approx(mean[0], rel=0.05)


def test_worst_case_bounds_monte_carlo():
    comps = two_parts(tol=0.006)
    wc = cu.worst_case(comps)
    mc = cu.monte_carlo(comps, 50_000, seed=5)
    assert wc["x"][0] <= mc[:, 0].min() and mc[:, 0].max() <= wc["x"][1]


def test_probability_outside_box():
    samples = np.array([[0, 0, 0], [0.05, 0, 0], [0, 0, 0.2], [0, 0, 0]])
    assert cu.probability_outside(samples, (0, 0, 0), (0.02, 0.02, 0.1)) == pytest.approx(0.5)


def test_csv_loads_example():
    comps = cu.load_csv("examples/data/cubesat_6u_components.csv")
    assert len(comps) == 13
    harness = next(c for c in comps if c.name == "Harness")
    assert harness.margin == pytest.approx(0.15)  # margin_pct overrides maturity


def test_uniform_mode_matches_monte_carlo():
    comps = two_parts(margin=0.1)
    sig = cu.analytical_sigma(comps, "uniform")
    mc = cu.monte_carlo(comps, 200_000, "uniform", seed=6)
    assert mc.std(0)[0] == pytest.approx(sig[0], rel=0.03)
    wc = cu.worst_case(comps, "uniform")
    assert wc["x"][0] <= mc[:, 0].min() and mc[:, 0].max() <= wc["x"][1]

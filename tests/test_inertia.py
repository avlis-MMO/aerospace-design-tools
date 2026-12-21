"""Checks for the inertia module against closed-form results."""
import itertools

import numpy as np
import pytest

from aerotools import inertia
from aerotools.cog_uncertainty import Component, load_csv


def test_solid_box():
    c = Component("box", 2.0, (0.3, -0.1, 0.2), 0.1, size=(0.1, 0.2, 0.3))
    expected = np.diag([0.2**2 + 0.3**2, 0.1**2 + 0.3**2, 0.1**2 + 0.2**2]) * 2 / 12
    assert inertia.inertia_tensor([c]) == pytest.approx(expected)


def test_dumbbell_parallel_axis():
    c = [Component("a", 1.0, (0, 0, 0.5), 0.1), Component("b", 3.0, (0, 0, -0.5), 0.1)]
    # reduced mass 0.75 kg at separation 1 m
    assert np.diag(inertia.inertia_tensor(c)) == pytest.approx([0.75, 0.75, 0.0])


def test_box_split_into_eight_equals_whole():
    parts = [Component(str(k), 1 / 8, tuple(np.array(k) * [0.025, 0.05, 0.075]), 0.1, size=(0.05, 0.1, 0.15))
             for k in itertools.product((-1, 1), repeat=3)]
    whole = Component("w", 1.0, (0, 0, 0), 0.1, size=(0.1, 0.2, 0.3))
    assert inertia.inertia_tensor(parts) == pytest.approx(inertia.inertia_tensor([whole]))


def test_product_of_inertia_sign():
    c = [Component("a", 1.0, (0.1, 0.1, 0), 0.1), Component("b", 1.0, (-0.1, -0.1, 0), 0.1)]
    assert inertia.inertia_tensor(c)[0, 1] == pytest.approx(-0.02)


def test_cad_inertia_matches_box_and_rejects_impossible():
    box = Component("b", 2.0, (0, 0, 0), 0.1, size=(0.1, 0.2, 0.3))
    cad = Component("c", 2.0, (0, 0, 0), 0.1, own_inertia=tuple(np.diag(inertia.inertia_tensor([box]))))
    assert inertia.inertia_tensor([cad]) == pytest.approx(inertia.inertia_tensor([box]))
    with pytest.raises(ValueError):
        inertia.inertia_tensor([Component("x", 1.0, (0, 0, 0), 0.1, own_inertia=(1.0, 0.1, 0.1))])


@pytest.mark.parametrize("mode", ["symmetric", "uniform", "growth"])
def test_analytical_matches_monte_carlo(mode):
    comps = [Component("a", 1.0, (0.05, 0.02, 0.1), 0.1, 0.003, size=(0.1, 0.1, 0.1)),
             Component("b", 2.0, (-0.02, 0.0, -0.1), 0.05, 0.003, size=(0.1, 0.1, 0.05)),
             Component("c", 0.5, (0.0, -0.04, 0.0), 0.2, 0.003)]
    mc = inertia.monte_carlo(comps, 100_000, mode, seed=2)
    assert mc.std(0) == pytest.approx(inertia.analytical_sigma(comps, mode), rel=0.06)


def test_mass_only_bounds_contain_uniform_samples():
    comps = load_csv("examples/data/minxss_3u.csv")
    lo, hi = inertia.mass_only_bounds(comps, "uniform")
    d = np.diagonal(inertia.monte_carlo(comps, 20_000, "uniform"), axis1=1, axis2=2)
    assert (d >= lo).all() and (d <= hi).all()

"""Checks for beams, bolts and the mass budget against hand calculations."""
import math
import pytest

from aerotools import sections, beams, bolts, mass_budget

E_AL = 71.0e9
RHO_AL = 2810


# --- beams ----------------------------------------------------------------
def test_cantilever_tip_load_hand_calc():
    s = sections.rectangle(0.010, 0.020)  # b=10, h=20 mm
    r = beams.bending("cantilever-tip", s, 0.5, E_AL, 100.0)
    i = 0.010 * 0.020**3 / 12
    assert r.moment == pytest.approx(50.0)
    assert r.stress == pytest.approx(50.0 * 0.010 / i)
    assert r.deflection == pytest.approx(100 * 0.5**3 / (3 * E_AL * i))


def test_uniform_load_cases_scale_correctly():
    s = sections.tube(0.020, 0.001)
    ss = beams.bending("simply-supported-uniform", s, 1.0, E_AL, 10.0)
    ff = beams.bending("fixed-fixed-uniform", s, 1.0, E_AL, 10.0)
    assert ss.moment == pytest.approx(10 / 8)
    assert ff.deflection == pytest.approx(ss.deflection / 5)  # 1/384 vs 5/384


def test_cantilever_frequency_and_tip_mass_limit():
    s = sections.tube(0.020, 0.001)
    f = beams.natural_frequency("cantilever", s, 0.5, E_AL, RHO_AL)
    m = RHO_AL * s.area
    assert f == pytest.approx(1.8751**2 / (2 * math.pi) * math.sqrt(E_AL * s.i_bend / (m * 0.5**4)), rel=1e-4)
    # Rayleigh with no tip mass should be close to the exact cantilever value (within ~1 %)
    approx = beams.natural_frequency("cantilever", s, 0.5, E_AL, RHO_AL, tip_mass=1e-12)
    assert approx == pytest.approx(f, rel=0.02)


# --- bolts ----------------------------------------------------------------
def joint(**kw):
    base = dict(size="M5", material="A4-80", grip=0.006, plate_e=E_AL, torque=4.0)
    base.update(kw)
    return bolts.BoltJoint(**base)


def test_m5_stress_area_matches_iso():
    assert joint().stress_area * 1e6 == pytest.approx(14.2, abs=0.05)


def test_preload_scatter_and_torque_formula():
    j = joint(torque_scatter=0.0, mu_thread=(0.12, 0.12), mu_head=(0.12, 0.12))
    assert j.preload_max == pytest.approx(j.preload_min)
    k = 0.16 * j.pitch + 0.58 * j.d2 * 0.12 + j.d_km / 2 * 0.12
    assert j.preload_max == pytest.approx(4.0 / k)
    assert joint().preload_max > joint().preload_min


def test_max_torque_hits_utilisation():
    j = joint()
    assert joint(torque=j.max_torque()).tightening_stress_utilisation() == pytest.approx(0.9)


def test_gapping_margin_zero_at_separation_load():
    j = joint()
    fa = j.preload_min / ((1 - j.load_factor) * 1.2)
    assert j.margins(axial=fa)["gapping"] == pytest.approx(0.0, abs=1e-12)


# --- mass budget ------------------------------------------------------------
def test_mass_budget_margins_and_cog():
    b = mass_budget.MassBudget().add(
        mass_budget.Item("A", "structure", 1.0, maturity="new", position=(0, 0, 0.1)),
        mass_budget.Item("B", "power", 0.5, quantity=2, maturity="off-the-shelf", position=(0, 0, -0.1)),
    )
    assert b.basic == pytest.approx(2.0)
    assert b.with_equipment_margin == pytest.approx(1.2 + 1.05)
    assert b.total == pytest.approx(2.25 * 1.2)
    assert b.centre_of_gravity()[2] == pytest.approx(0.0)

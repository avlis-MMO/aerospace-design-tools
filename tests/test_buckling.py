"""Checks against hand calculations and textbook limits."""
import math
import pytest

from aerotools import sections, buckling, margins

E_AL = 71.0e9  # Al 7075-T6 [Pa]
SY_AL = 503e6  # Al 7075-T6 yield [Pa]


def test_tube_properties_match_hand_calc():
    s = sections.tube(0.020, 0.001)  # 20 x 1 mm tube
    assert s.area == pytest.approx(5.969e-5, rel=1e-3)
    assert s.i_min == pytest.approx(2.701e-9, rel=1e-3)


def test_euler_slender_column():
    s = sections.solid_rod(0.010)
    r = buckling.critical_load(s, 1.0, E_AL, SY_AL, "pinned-pinned")
    assert r.regime == "Euler"
    assert r.critical_load == pytest.approx(math.pi**2 * E_AL * s.i_min / 1.0**2, rel=1e-9)


def test_johnson_short_column_below_yield_and_below_euler():
    s = sections.solid_rod(0.020)
    r = buckling.critical_load(s, 0.10, E_AL, SY_AL, "pinned-pinned")
    assert r.regime == "Johnson"
    euler = math.pi**2 * E_AL / r.slenderness**2
    assert r.critical_stress < SY_AL
    assert r.critical_stress < euler


def test_curves_meet_at_transition():
    # At the transition slenderness both formulas give s_y / 2.
    s = sections.solid_rod(0.010)
    transition = math.sqrt(2 * math.pi**2 * E_AL / SY_AL)
    length = transition * s.r_gyration
    r = buckling.critical_load(s, length, E_AL, SY_AL)
    assert r.critical_stress == pytest.approx(SY_AL / 2, rel=1e-9)


def test_fixed_free_is_quarter_of_pinned_with_theory_k():
    s = sections.solid_rod(0.005)
    pinned = buckling.critical_load(s, 1.0, E_AL, SY_AL, "pinned-pinned", design_k=False)
    cant = buckling.critical_load(s, 1.0, E_AL, SY_AL, "fixed-free", design_k=False)
    assert cant.critical_load == pytest.approx(pinned.critical_load / 4, rel=1e-9)


def test_margin_of_safety():
    m = margins.margin_of_safety(applied=1000, allowable=1500, fos=1.25, design_factor=1.0)
    assert m.mos == pytest.approx(0.2)
    assert m.passes


@pytest.mark.parametrize("bad", [0, -1])
def test_rejects_non_positive_dimensions(bad):
    with pytest.raises(ValueError):
        sections.solid_rod(bad)

"""The newer modules checked with a second, independent method, plus limits and bad input."""
import math

import numpy as np
import pytest

from aerotools import mechanisms, orbit_power, thermal, threads, tolerances, vibration


# --- vibration ----------------------------------------------------------------
def test_frequency_and_stiffness_are_inverse():
    k = vibration.stiffness_for_frequency(140, 0.7)
    assert vibration.sdof_frequency(k, 0.7) == pytest.approx(140)


def test_psd_area_matches_numerical_integration():
    pts = [(20, 0.013), (50, 0.08), (800, 0.08), (2000, 0.013)]
    f = np.geomspace(20, 2000, 400_001)
    p = np.exp(np.interp(np.log(f), np.log([x for x, _ in pts]), np.log([y for _, y in pts])))
    area = float(np.sum((p[1:] + p[:-1]) / 2 * np.diff(f)))
    assert vibration.psd_grms(pts) == pytest.approx(math.sqrt(area), rel=1e-6)


def test_psd_slope_of_minus_one():
    assert vibration.psd_grms([(10, 1.0), (100, 0.1)]) == pytest.approx(math.sqrt(10 * math.log(10)))


def test_miles_matches_integrated_transfer_function():
    f0, q, psd = 150.0, 10.0, 0.1
    f = np.linspace(0.01, 60_000, 2_000_001)
    r, z = f / f0, 1 / (2 * q)
    h2 = (1 + (2 * z * r) ** 2) / ((1 - r**2) ** 2 + (2 * z * r) ** 2)
    grms = math.sqrt(psd * float(np.sum((h2[1:] + h2[:-1]) / 2 * np.diff(f))))
    assert vibration.miles_grms(f0, q, psd) == pytest.approx(grms, rel=0.01)


# --- thermal ------------------------------------------------------------------
def test_mismatch_stress_balances_forces():
    args = dict(delta_t=80.0)
    s1 = thermal.mismatch_stress(71.7e9, 23.6e-6, 113.8e9, 8.6e-6, area_ratio=0.5, **args)
    s2 = thermal.mismatch_stress(113.8e9, 8.6e-6, 71.7e9, 23.6e-6, area_ratio=2.0, **args)
    assert s1 + 0.5 * s2 == pytest.approx(0, abs=1)
    assert s1 < 0 < s2  # the part that wants to grow more is squeezed when hot


def test_plate_radiating_on_both_sides_is_colder():
    one = thermal.sunlit_plate_temperature(0.9, 0.85)
    both = thermal.sunlit_plate_temperature(0.9, 0.85, 0.85)
    assert both == pytest.approx(one / 2**0.25)


# --- tolerances -----------------------------------------------------------------
def test_rss_matches_monte_carlo():
    dims = [(30, 0.1), (-12, 0.05), (-10, 0.05), (-7.5, 0.1)]
    rng = np.random.default_rng(1)
    gap = sum(rng.normal(x, t / 3, 400_000) for x, t in dims)
    s = tolerances.stack(dims)
    assert s.nominal == pytest.approx(0.5)
    assert s.worst_range == pytest.approx((0.2, 0.8))
    assert 3 * gap.std() == pytest.approx(s.rss, rel=0.01)


def test_fit_kinds():
    assert tolerances.fit(6, "H7/g6").clearance == (4, 24)
    assert tolerances.fit(6, "H7/g6").kind == "clearance"
    assert tolerances.fit(6, "H7/k6").kind == "transition"
    assert tolerances.fit(6, "H7/p6").kind == "interference"


# --- mechanisms -------------------------------------------------------------------
def test_blade_formulas_match_beam_elements():
    e, length, b, t, x = 113.8e9, 0.020, 0.010, 0.0003, 0.001
    i = b * t**3 / 12
    k = e * i / length**3 * np.array([
        [12, 6 * length, -12, 6 * length], [6 * length, 4 * length**2, -6 * length, 2 * length**2],
        [-12, -6 * length, 12, -6 * length], [6 * length, 2 * length**2, -6 * length, 4 * length**2]])
    reaction = k @ np.array([0, 0, x, 0])
    r = mechanisms.parallel_blades(length, b, t, e, x)
    assert r["stiffness"] * x == pytest.approx(2 * reaction[2])
    assert r["stress"] == pytest.approx(abs(reaction[1]) * (t / 2) / i)


def test_wahl_stress_is_higher_than_the_static_value():
    a = mechanisms.spring_stress(0.0005, 0.004, 2.0)
    assert a > mechanisms.spring_stress(0.0005, 0.004, 2.0, wahl=False)


def test_rolled_strip_limit_for_a_large_drum():
    s = mechanisms.rolled_strip_stress(8e-5, 10.0, 128e9, 0.3)
    assert s == pytest.approx(128e9 * 8e-5 / 10.0 / 0.91, rel=1e-4)


# --- threads and holes --------------------------------------------------------------
def test_engagement_gives_equal_strength():
    length = threads.engagement_for_bolt_failure("M3", 800e6, 505e6)
    assert threads.pullout_load("M3", length, 505e6) == pytest.approx(800e6 * 5.03e-6)
    assert 1.5 < length / 0.003 < 2.0  # aluminium holes need about 1.5 to 2 diameters


def test_small_hole_gives_kt_of_three():
    assert threads.kt_hole_in_plate(1e-6, 1.0) == pytest.approx(3.0, abs=1e-4)


def test_von_mises_from_principal_stresses():
    s1, s2 = np.linalg.eigvalsh([[100.0, 50.0], [50.0, 0.0]])
    assert threads.von_mises(100, 0, 50) == pytest.approx(math.sqrt(s1**2 - s1 * s2 + s2**2))


# --- orbit and power -------------------------------------------------------------------
@pytest.mark.parametrize("beta", [0, 30, 60, 80])
def test_eclipse_matches_stepping_around_the_orbit(beta):
    h = 500e3
    a, b = orbit_power.R_EARTH + h, math.radians(beta)
    th = np.linspace(0, 2 * math.pi, 720_001)[:-1]
    along_sun = a * math.cos(b) * np.cos(th)
    across = np.sqrt(a**2 - along_sun**2)
    dark = (along_sun < 0) & (across < orbit_power.R_EARTH)
    assert orbit_power.eclipse_fraction(h, beta) == pytest.approx(dark.mean(), abs=1e-5)


def test_required_power_closes_the_energy_balance():
    load, h, eff = 14.0, 500e3, 0.95
    p = orbit_power.required_array_power(load, h)
    e = orbit_power.eclipse_fraction(h)
    assert (p - load) * (1 - e) * eff == pytest.approx(load * e / eff)
    assert orbit_power.required_array_power(load, h, beta_deg=89) == pytest.approx(load)


# --- bad input ----------------------------------------------------------------------------
@pytest.mark.parametrize("call", [
    lambda: vibration.sdof_frequency(-1, 1), lambda: vibration.psd_grms([(20, 0.1)]),
    lambda: thermal.sunlit_plate_temperature(0.2, 0.0), lambda: tolerances.fit(100, "H7/g6"),
    lambda: tolerances.fit(10, "G7/h6"), lambda: mechanisms.spring_stress(1, 1, 1),
    lambda: threads.shear_out_stress(1, 3, 1, 1), lambda: threads.kt_hole_in_plate(2, 1),
    lambda: orbit_power.battery_capacity(10, 500e3, 0), lambda: tolerances.stack([]),
])
def test_bad_input_is_refused(call):
    with pytest.raises(ValueError):
        call()

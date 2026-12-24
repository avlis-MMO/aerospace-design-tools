"""Every case in examples/validation.py must stay close to the published number."""
import pytest

from aerotools import margins, mechanisms, threads, tolerances
from examples.validation import CASES


@pytest.mark.parametrize("case", CASES, ids=lambda c: c.name)
def test_matches_published_result(case):
    assert case.result == pytest.approx(case.published, rel=case.rel)


@pytest.mark.parametrize("diameter, code, limits", [  # ISO 286-2 tables, micrometres
    (5, "f7", (-22, -10)), (8, "f7", (-28, -13)), (15, "f7", (-34, -16)), (25, "f7", (-41, -20)),
    (40, "f7", (-50, -25)), (60, "f7", (-60, -30)), (5, "g6", (-12, -4)), (5, "h6", (-8, 0)),
    (8, "h6", (-9, 0)), (15, "h6", (-11, 0)), (25, "h6", (-13, 0)), (40, "h6", (-16, 0)),
    (2, "m6", (2, 8)), (2, "n6", (4, 10)), (2, "p6", (6, 12)),
])
def test_iso_286_shaft_limits(diameter, code, limits):
    assert tolerances.shaft_limits(diameter, code) == limits


@pytest.mark.parametrize("size, holes, tap", [  # ISO 273 chart and tap drill chart, millimetres
    ("M1.6", (1.7, 1.8, 2.0), 1.25), ("M2", (2.2, 2.4, 2.6), 1.6), ("M2.5", (2.7, 2.9, 3.1), 2.05),
    ("M3", (3.2, 3.4, 3.6), 2.5), ("M4", (4.3, 4.5, 4.8), 3.3), ("M5", (5.3, 5.5, 5.8), 4.2),
    ("M6", (6.4, 6.6, 7.0), 5.0), ("M8", (8.4, 9.0, 10.0), 6.8), ("M10", (10.5, 11.0, 12.0), 8.5),
    ("M12", (13.0, 13.5, 14.5), 10.2),
])
def test_hole_sizes(size, holes, tap):
    assert threads.METRIC[size][3:] == holes
    assert threads.METRIC[size][2] == tap


def test_ecss_actuation_factors():
    """ECSS-E-ST-33-01C Rev.2: 2 x (1.1 I + 1.2 S + 3 FR ...), friction 1.5 once measured."""
    assert mechanisms.ecss_required_actuation(inertia=1) == pytest.approx(2.2)
    assert mechanisms.ecss_required_actuation(spring=1) == pytest.approx(2.4)
    assert mechanisms.ecss_required_actuation(friction=1) == pytest.approx(6.0)
    assert mechanisms.ecss_required_actuation(friction=1, measured=True) == pytest.approx(3.0)
    assert mechanisms.ecss_required_actuation(delivered=1) == pytest.approx(1.25)


def test_ecss_margin_example():
    """ECSS-E-ST-32-10C metallic parts, verified by test: FOSY 1.1, here with KM 1.2."""
    m = margins.margin_of_safety(150e6, 435e6, fos=1.1, design_factor=1.2)
    assert m.mos == pytest.approx(435 / (150 * 1.32) - 1)

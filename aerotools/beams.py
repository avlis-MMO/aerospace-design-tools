"""Beam bending and first natural frequency for standard cases.

Bending (Euler-Bernoulli, small deflections, linear elastic):
    stress  sigma = M_max / Z            (Z = I / c)
    shear   tau_avg = V_max / A          (average; peak is 1.5x for a rectangle, 2x for a thin tube)

Load cases (P = point load [N], w = distributed load [N/m], L = length [m]):

    case                         M_max        V_max   deflection_max
    cantilever, tip load         P L          P       P L^3 / (3 E I)
    cantilever, uniform load     w L^2 / 2    w L     w L^4 / (8 E I)
    simply supported, centre P   P L / 4      P / 2   P L^3 / (48 E I)
    simply supported, uniform    w L^2 / 8    w L / 2 5 w L^4 / (384 E I)
    fixed-fixed, centre P        P L / 8      P / 2   P L^3 / (192 E I)
    fixed-fixed, uniform         w L^2 / 12   w L / 2 w L^4 / (384 E I)

First natural frequency of a uniform beam (m = mass per length [kg/m]):
    f1 = (lambda^2 / (2 pi)) * sqrt(E I / (m L^4))
    lambda = 1.8751 (cantilever), pi (simply supported), 4.7300 (fixed-fixed)

Cantilever with a tip mass M (Rayleigh, 0.24 m L of the beam acts at the tip):
    f1 = (1 / (2 pi)) * sqrt( (3 E I / L^3) / (M + 0.24 m L) )
"""
from dataclasses import dataclass
import math

from .sections import Section

_CASES = {
    # name: (M_max coeff, V_max coeff, deflection coeff, kind)
    "cantilever-tip": (1.0, 1.0, 1 / 3, "point"),
    "cantilever-uniform": (1 / 2, 1.0, 1 / 8, "uniform"),
    "simply-supported-centre": (1 / 4, 1 / 2, 1 / 48, "point"),
    "simply-supported-uniform": (1 / 8, 1 / 2, 5 / 384, "uniform"),
    "fixed-fixed-centre": (1 / 8, 1 / 2, 1 / 192, "point"),
    "fixed-fixed-uniform": (1 / 12, 1 / 2, 1 / 384, "uniform"),
}

_LAMBDA = {"cantilever": 1.87510, "simply-supported": math.pi, "fixed-fixed": 4.73004}


@dataclass(frozen=True)
class BendingResult:
    moment: float  # M_max [N m]
    shear: float  # V_max [N]
    stress: float  # max bending stress [Pa]
    shear_stress_avg: float  # V / A [Pa]
    deflection: float  # max deflection [m]


def bending(case: str, section: Section, length: float, e_modulus: float, load: float) -> BendingResult:
    """Max moment, shear, stress and deflection.

    load is a point load P [N] for point cases, or a distributed load w [N/m]
    for uniform cases (e.g. self-weight x g-level).
    """
    try:
        cm, cv, cd, kind = _CASES[case]
    except KeyError:
        raise ValueError(f"unknown case {case!r}; use one of {list(_CASES)}")
    if length <= 0 or e_modulus <= 0:
        raise ValueError("length and E must be positive")
    point = kind == "point"  # a uniform load w carries one extra power of L
    moment = cm * load * length ** (1 if point else 2)
    shear = cv * load * (1 if point else length)
    defl = cd * load * length ** (3 if point else 4) / (e_modulus * section.i_bend)
    return BendingResult(moment, shear, moment / section.section_modulus, shear / section.area, defl)


def natural_frequency(support: str, section: Section, length: float, e_modulus: float,
                      density: float, tip_mass: float = 0.0) -> float:
    """First bending frequency [Hz] of a uniform beam, optionally a cantilever with a tip mass."""
    if support not in _LAMBDA:
        raise ValueError(f"unknown support {support!r}; use one of {list(_LAMBDA)}")
    m = density * section.area  # kg/m
    ei = e_modulus * section.i_bend
    if tip_mass:
        if support != "cantilever":
            raise ValueError("tip mass formula is for cantilevers only")
        k = 3 * ei / length**3
        return math.sqrt(k / (tip_mass + 0.24 * m * length)) / (2 * math.pi)
    lam = _LAMBDA[support]
    return lam**2 / (2 * math.pi) * math.sqrt(ei / (m * length**4))

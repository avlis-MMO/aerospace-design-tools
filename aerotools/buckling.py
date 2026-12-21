"""Column buckling: Euler for slender columns, Johnson parabola for short ones.

Theory
------
Euler critical load:        P_cr = pi^2 E I / (K L)^2
Euler critical stress:      s_cr = pi^2 E / (K L / r)^2
Transition slenderness:     (KL/r)_t = sqrt(2 pi^2 E / s_y)
Johnson (KL/r < transition): s_cr = s_y - (s_y^2 / (4 pi^2 E)) (KL/r)^2

Below the transition slenderness Euler over-predicts the strength because the
material yields before it buckles elastically, so Johnson is used instead.
"""
from dataclasses import dataclass
import math

from .sections import Section

# Effective length factor K for ideal end conditions.
# The "recommended" design values (AISC) account for imperfect fixity.
END_CONDITIONS = {
    "pinned-pinned": {"theory": 1.0, "design": 1.0},
    "fixed-free": {"theory": 2.0, "design": 2.1},
    "fixed-pinned": {"theory": 0.699, "design": 0.80},
    "fixed-fixed": {"theory": 0.5, "design": 0.65},
}


@dataclass(frozen=True)
class BucklingResult:
    slenderness: float  # KL/r [-]
    transition_slenderness: float  # (KL/r)_t [-]
    regime: str  # "Euler" or "Johnson"
    critical_stress: float  # [Pa]
    critical_load: float  # [N]


def effective_length_factor(end: str, design: bool = True) -> float:
    try:
        return END_CONDITIONS[end]["design" if design else "theory"]
    except KeyError:
        raise ValueError(f"unknown end condition {end!r}; use one of {list(END_CONDITIONS)}")


def critical_load(
    section: Section,
    length: float,
    e_modulus: float,
    yield_strength: float,
    end: str = "pinned-pinned",
    design_k: bool = True,
) -> BucklingResult:
    """Critical buckling load of a straight, centrally loaded column."""
    if length <= 0 or e_modulus <= 0 or yield_strength <= 0:
        raise ValueError("length, E and yield strength must be positive")

    k = effective_length_factor(end, design_k)
    slenderness = k * length / section.r_gyration
    transition = math.sqrt(2 * math.pi**2 * e_modulus / yield_strength)

    if slenderness >= transition:
        regime = "Euler"
        stress = math.pi**2 * e_modulus / slenderness**2
    else:
        regime = "Johnson"
        stress = yield_strength - (yield_strength**2 / (4 * math.pi**2 * e_modulus)) * slenderness**2

    return BucklingResult(slenderness, transition, regime, stress, stress * section.area)

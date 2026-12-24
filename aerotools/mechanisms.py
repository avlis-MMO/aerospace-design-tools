"""Mechanisms: springs, flexures, rolled strips and ECSS actuation margins.

Helical spring (round wire, mean coil diameter D, n active coils):
    k = G d^4 / (8 D^3 n)          tau = K 8 F D / (pi d^3)
    K = 1 + 0.5/C (direct shear only) or Wahl (adds the curvature),  C = D / d

Parallel blades, both ends clamped, moved sideways by x:
    k = 24 E I / L^3               sigma = 3 E t x / L^2       drop = 0.6 x^2 / L

Strip rolled on a drum of diameter D_d (wide strip, so plane strain):
    sigma = E eps / (1 - nu^2),    eps = t / (D_d + t)

Actuation (ECSS-E-ST-33-01C Rev.2, clause 4.7.5.3): the actuator must give at least
    F_min = 2 (1.1 I + 1.2 S + 1.5 HM + 3 FR + 3 HY + 3 HA + 3 HD) + 1.25 (F_D + F_L)
Friction, hysteresis and harness factors may drop to 1.5 once they are measured.
"""
import math


def spring_rate(wire: float, mean_diameter: float, active_coils: float, shear_modulus: float) -> float:
    """Stiffness [N/m] of a helical compression or extension spring."""
    _positive(wire=wire, mean_diameter=mean_diameter, active_coils=active_coils, shear_modulus=shear_modulus)
    return shear_modulus * wire**4 / (8 * mean_diameter**3 * active_coils)


def spring_stress(wire: float, mean_diameter: float, force: float, wahl: bool = True) -> float:
    """Highest shear stress in the wire [Pa]. wahl=False gives the static, no-curvature value."""
    _positive(wire=wire, mean_diameter=mean_diameter)
    c = mean_diameter / wire
    if c <= 1:
        raise ValueError("the mean diameter must be larger than the wire")
    k = (4 * c - 1) / (4 * c - 4) + 0.615 / c if wahl else 1 + 0.5 / c
    return k * 8 * force * mean_diameter / (math.pi * wire**3)


def parallel_blades(length: float, width: float, thickness: float, e_modulus: float,
                    travel: float) -> dict:
    """Two parallel leaf flexures: stiffness [N/m], stress [Pa] and parasitic drop [m]."""
    _positive(length=length, width=width, thickness=thickness, e_modulus=e_modulus)
    i = width * thickness**3 / 12
    return {"stiffness": 24 * e_modulus * i / length**3,
            "stress": 3 * e_modulus * thickness * abs(travel) / length**2,
            "drop": 0.6 * travel**2 / length}


def rolled_strip_stress(thickness: float, drum_diameter: float, e_modulus: float, poisson: float) -> float:
    """Bending stress [Pa] in a wide flat strip wrapped around a drum.

    A curved tape spring must also be flattened across its width, which adds stress.
    """
    _positive(thickness=thickness, drum_diameter=drum_diameter, e_modulus=e_modulus)
    return e_modulus * thickness / (drum_diameter + thickness) / (1 - poisson**2)


def ecss_required_actuation(inertia: float = 0.0, spring: float = 0.0, magnetic: float = 0.0,
                            friction: float = 0.0, hysteresis: float = 0.0, harness: float = 0.0,
                            adhesion: float = 0.0, external_inertia: float = 0.0,
                            delivered: float = 0.0, measured: bool = False) -> float:
    """Smallest actuator force or torque for the given worst-case resistances (all same unit)."""
    f = 1.5 if measured else 3.0
    resist = 1.1 * inertia + 1.2 * spring + 1.5 * magnetic + f * (friction + hysteresis + harness) + 3 * adhesion
    return 2 * resist + 1.25 * (external_inertia + delivered)


def _positive(**values: float) -> None:
    for name, value in values.items():
        if value <= 0:
            raise ValueError(f"{name} must be positive, got {value}")

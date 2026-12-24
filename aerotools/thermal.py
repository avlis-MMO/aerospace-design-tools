"""Thermal hand calculations: expansion, conduction and radiative balance.

    free expansion            dL = alpha L dT
    two parts locked together sigma_1 = -sigma_2 A_2 / A_1,  from equal length and force balance
    conduction                dT = Q L / (k A)
    flat plate in the sun     (alpha_s - eta) S = (eps_front + eps_back) sigma T^4
"""

STEFAN_BOLTZMANN = 5.670374419e-8  # [W/(m^2 K^4)]
SOLAR_CONSTANT = 1361.0  # at 1 AU [W/m^2]


def expansion(alpha: float, length: float, delta_t: float) -> float:
    """Free change of length [m]."""
    return alpha * length * delta_t


def mismatch_stress(e1: float, alpha1: float, e2: float, alpha2: float, delta_t: float,
                    area_ratio: float = 1.0) -> float:
    """Stress in part 1 [Pa] when two parts must keep the same length (negative = compression).

    area_ratio = A_2 / A_1. No bending: both parts are assumed symmetric about the load line.
    """
    if e1 <= 0 or e2 <= 0 or area_ratio <= 0:
        raise ValueError("moduli and area_ratio must be positive")
    common = (e1 * alpha1 + e2 * area_ratio * alpha2) / (e1 + e2 * area_ratio)
    return e1 * (common - alpha1) * delta_t


def conduction_delta_t(heat: float, length: float, conductivity: float, area: float) -> float:
    """Temperature difference [K] needed to push heat [W] along a bar."""
    if conductivity <= 0 or area <= 0:
        raise ValueError("conductivity and area must be positive")
    return heat * length / (conductivity * area)


def sunlit_plate_temperature(absorptivity: float, emissivity_front: float, emissivity_back: float = 0.0,
                             flux: float = SOLAR_CONSTANT, efficiency: float = 0.0) -> float:
    """Steady temperature [K] of a flat plate facing the sun. No Earth heat, no conduction.

    efficiency is the part of the sunlight turned into electricity (solar cells).
    """
    eps = emissivity_front + emissivity_back
    if eps <= 0 or absorptivity <= efficiency:
        raise ValueError("need some emissivity, and absorptivity above the electrical efficiency")
    return ((absorptivity - efficiency) * flux / (eps * STEFAN_BOLTZMANN)) ** 0.25

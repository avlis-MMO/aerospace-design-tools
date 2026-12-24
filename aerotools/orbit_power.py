"""Eclipse and power balance of a small satellite in a circular low Earth orbit.

    period            T = 2 pi sqrt(a^3 / mu)
    eclipse fraction  f = acos( sqrt(h^2 + 2 R h) / ((R + h) cos beta) ) / pi     (cylindrical shadow)
    sun-synchronous   cos i = -(2 a^(7/2) (1 - e^2)^2 / (3 sqrt(mu) J2 R^2)) dOmega/dt,  e = 0
beta is the angle between the sun and the orbit plane.

The balance is for a panel that always faces the sun, and a constant load:
    energy into the battery in sunlight x charge efficiency >= energy taken in eclipse / discharge efficiency
"""
import math

R_EARTH = 6378137.0  # [m]
MU_EARTH = 3.986004418e14  # [m^3/s^2]
J2 = 1.08263e-3
SUN_RATE = 2 * math.pi / (365.2422 * 86400)  # mean motion of the sun [rad/s]


def period(altitude: float) -> float:
    """Orbital period [s]."""
    return 2 * math.pi * math.sqrt((R_EARTH + altitude) ** 3 / MU_EARTH)


def sun_synchronous_inclination(altitude: float) -> float:
    """Inclination [deg] of a circular sun-synchronous orbit."""
    a = R_EARTH + altitude
    c = -2 * a**3.5 * SUN_RATE / (3 * math.sqrt(MU_EARTH) * J2 * R_EARTH**2)
    if c < -1:
        raise ValueError("no sun-synchronous orbit at this altitude")
    return math.degrees(math.acos(c))


def eclipse_fraction(altitude: float, beta_deg: float = 0.0) -> float:
    """Part of the orbit spent in shadow, 0 when the orbit sees the sun all the time."""
    cos_beta = math.cos(math.radians(beta_deg))
    x = math.sqrt(altitude**2 + 2 * R_EARTH * altitude) / ((R_EARTH + altitude) * max(cos_beta, 1e-12))
    return 0.0 if x >= 1 else math.acos(x) / math.pi


def required_array_power(load: float, altitude: float, beta_deg: float = 0.0,
                         charge_eff: float = 0.95, discharge_eff: float = 0.95) -> float:
    """Power [W] the sun-facing array must give in sunlight to close the balance. No margin."""
    ecl = eclipse_fraction(altitude, beta_deg)
    return load * (1 + ecl / (1 - ecl) / (charge_eff * discharge_eff))


def battery_capacity(load: float, altitude: float, depth_of_discharge: float, beta_deg: float = 0.0,
                     discharge_eff: float = 0.95) -> float:
    """Battery size [Wh] so one eclipse uses only the allowed depth of discharge."""
    if not 0 < depth_of_discharge <= 1:
        raise ValueError("depth of discharge must be above 0 and up to 1")
    hours = eclipse_fraction(altitude, beta_deg) * period(altitude) / 3600
    return load * hours / discharge_eff / depth_of_discharge

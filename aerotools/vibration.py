"""Vibration: single-mass systems, flat plates, sine and random levels.

    one mass on a spring     f = sqrt(k / m) / (2 pi)
    simply supported plate   f = (pi / 2) (1/a^2 + 1/b^2) sqrt(D / m_a),   D = E t^3 / (12 (1 - nu^2))
    Miles' equation          g_rms = sqrt(pi/2 f Q PSD)      (one mass, PSD flat around f)
    sine                     x = a / (2 pi f)^2              (zero to peak)

A PSD given as straight lines on log-log axes is integrated exactly, segment by segment:
    PSD(f) = P1 (f / f1)^n,   n = ln(P2 / P1) / ln(f2 / f1)
"""
import math

G0 = 9.80665  # standard gravity [m/s^2]


def sdof_frequency(stiffness: float, mass: float) -> float:
    """Natural frequency [Hz] of a mass [kg] on a spring [N/m]."""
    _positive(stiffness=stiffness, mass=mass)
    return math.sqrt(stiffness / mass) / (2 * math.pi)


def stiffness_for_frequency(frequency: float, mass: float) -> float:
    """Stiffness [N/m] that gives a natural frequency [Hz]."""
    _positive(frequency=frequency, mass=mass)
    return (2 * math.pi * frequency) ** 2 * mass


def plate_frequency(a: float, b: float, thickness: float, e_modulus: float, poisson: float,
                    mass_per_area: float) -> float:
    """First frequency [Hz] of a rectangular plate, simply supported on all four edges.

    mass_per_area [kg/m^2] includes anything spread over the plate, such as components on a PCB.
    """
    _positive(a=a, b=b, thickness=thickness, e_modulus=e_modulus, mass_per_area=mass_per_area)
    d = e_modulus * thickness**3 / (12 * (1 - poisson**2))
    return math.pi / 2 * (1 / a**2 + 1 / b**2) * math.sqrt(d / mass_per_area)


def miles_grms(frequency: float, q: float, psd: float) -> float:
    """RMS response [g] of one mass to random vibration; psd [g^2/Hz] at its frequency."""
    _positive(frequency=frequency, q=q, psd=psd)
    return math.sqrt(math.pi / 2 * frequency * q * psd)


def psd_grms(points) -> float:
    """Overall level [g rms] of a profile given as (frequency [Hz], PSD [g^2/Hz]) breakpoints."""
    pts = sorted((float(f), float(p)) for f, p in points)
    if len(pts) < 2 or any(f <= 0 or p <= 0 for f, p in pts):
        raise ValueError("give at least two breakpoints with positive values")
    area = 0.0
    for (f1, p1), (f2, p2) in zip(pts, pts[1:]):
        if f1 == f2:  # vertical step in the profile
            continue
        n = math.log(p2 / p1) / math.log(f2 / f1)
        if abs(n + 1) < 1e-9:
            area += p1 * f1 * math.log(f2 / f1)
        else:
            area += p1 / (n + 1) * (f2 * (f2 / f1) ** n - f1)
    return math.sqrt(area)


def sine_amplitude(frequency: float, acceleration_g: float) -> float:
    """Zero-to-peak displacement [m] of a sine at a given acceleration [g]."""
    _positive(frequency=frequency)
    return acceleration_g * G0 / (2 * math.pi * frequency) ** 2


def _positive(**values: float) -> None:
    for name, value in values.items():
        if value <= 0:
            raise ValueError(f"{name} must be positive, got {value}")

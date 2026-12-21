"""Cross-section properties for common structural members.

All functions use consistent SI units: metres in, m^2 / m^4 out.
"""
from dataclasses import dataclass
import math


@dataclass(frozen=True)
class Section:
    name: str
    area: float  # A [m^2]
    i_min: float  # smallest second moment of area [m^4]

    @property
    def r_gyration(self) -> float:
        """Radius of gyration r = sqrt(I/A) [m]."""
        return math.sqrt(self.i_min / self.area)


def solid_rod(d: float) -> Section:
    """Solid circular rod of diameter d."""
    _positive(d=d)
    return Section("solid rod", math.pi * d**2 / 4, math.pi * d**4 / 64)


def tube(d_out: float, t: float) -> Section:
    """Thin or thick circular tube: outer diameter d_out, wall thickness t."""
    _positive(d_out=d_out, t=t)
    if 2 * t >= d_out:
        raise ValueError("wall thickness must be less than half the outer diameter")
    d_in = d_out - 2 * t
    return Section(
        "tube",
        math.pi * (d_out**2 - d_in**2) / 4,
        math.pi * (d_out**4 - d_in**4) / 64,
    )


def rectangle(b: float, h: float) -> Section:
    """Solid rectangle b x h; buckles about the weak axis."""
    _positive(b=b, h=h)
    return Section("rectangle", b * h, min(b * h**3, h * b**3) / 12)


def square_tube(b: float, t: float) -> Section:
    """Square hollow section, outer side b, wall t."""
    _positive(b=b, t=t)
    if 2 * t >= b:
        raise ValueError("wall thickness must be less than half the side")
    bi = b - 2 * t
    return Section("square tube", b**2 - bi**2, (b**4 - bi**4) / 12)


def _positive(**dims: float) -> None:
    for name, value in dims.items():
        if value <= 0:
            raise ValueError(f"{name} must be positive, got {value}")

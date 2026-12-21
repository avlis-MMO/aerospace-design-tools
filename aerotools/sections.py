"""Cross-section properties for common structural members.

All functions use consistent SI units: metres in, m^2 / m^4 out.

Two second moments are kept:
- i_min:  the weakest axis, used for column buckling (a column buckles about it).
- i_bend: the axis you load in bending. For a rectangle b x h, the load acts
          along h (h is the depth), so i_bend = b h^3 / 12 and c = h / 2.
"""
from dataclasses import dataclass
import math


@dataclass(frozen=True)
class Section:
    name: str
    area: float  # A [m^2]
    i_min: float  # smallest second moment of area [m^4]
    i_bend: float  # second moment about the bending axis [m^4]
    c: float  # distance from neutral axis to extreme fibre [m]

    @property
    def r_gyration(self) -> float:
        """Radius of gyration about the weakest axis, r = sqrt(I_min/A) [m]."""
        return math.sqrt(self.i_min / self.area)

    @property
    def section_modulus(self) -> float:
        """Elastic section modulus Z = I_bend / c [m^3]; bending stress = M / Z."""
        return self.i_bend / self.c


def solid_rod(d: float) -> Section:
    """Solid circular rod of diameter d."""
    _positive(d=d)
    i = math.pi * d**4 / 64
    return Section("solid rod", math.pi * d**2 / 4, i, i, d / 2)


def tube(d_out: float, t: float) -> Section:
    """Circular tube: outer diameter d_out, wall thickness t."""
    _positive(d_out=d_out, t=t)
    if 2 * t >= d_out:
        raise ValueError("wall thickness must be less than half the outer diameter")
    d_in = d_out - 2 * t
    i = math.pi * (d_out**4 - d_in**4) / 64
    return Section("tube", math.pi * (d_out**2 - d_in**2) / 4, i, i, d_out / 2)


def rectangle(b: float, h: float) -> Section:
    """Solid rectangle, width b, depth h (bending load acts along h)."""
    _positive(b=b, h=h)
    return Section("rectangle", b * h, min(b * h**3, h * b**3) / 12, b * h**3 / 12, h / 2)


def square_tube(b: float, t: float) -> Section:
    """Square hollow section, outer side b, wall t."""
    _positive(b=b, t=t)
    if 2 * t >= b:
        raise ValueError("wall thickness must be less than half the side")
    bi = b - 2 * t
    i = (b**4 - bi**4) / 12
    return Section("square tube", b**2 - bi**2, i, i, b / 2)


def _positive(**dims: float) -> None:
    for name, value in dims.items():
        if value <= 0:
            raise ValueError(f"{name} must be positive, got {value}")

"""Tolerances: stacks, ISO 286 fits (up to 80 mm) and true position.

Stack: give each dimension with its sign in the loop, positive for the one that opens the gap.
    worst case   T = sum |t_i|          RSS   T = sqrt(sum t_i^2)
RSS assumes independent, centred parts, so it suits series production, not one-off hardware.

Fits: limits in micrometres from the ISO 286 tables, hole basis (H) with shafts d e f g h k m n p.
"""
from dataclasses import dataclass
import math

_SIZES = [3, 6, 10, 18, 30, 50, 80]  # upper limit of each size range [mm]
_IT = {  # standard tolerance grades [um]
    5: [4, 5, 6, 8, 9, 11, 13], 6: [6, 8, 9, 11, 13, 16, 19], 7: [10, 12, 15, 18, 21, 25, 30],
    8: [14, 18, 22, 27, 33, 39, 46], 9: [25, 30, 36, 43, 52, 62, 74],
}
_UPPER = {  # shafts below nominal: upper deviation es [um]
    "d": [-20, -30, -40, -50, -65, -80, -100], "e": [-14, -20, -25, -32, -40, -50, -60],
    "f": [-6, -10, -13, -16, -20, -25, -30], "g": [-2, -4, -5, -6, -7, -9, -10], "h": [0] * 7,
}
_LOWER = {  # shafts at or above nominal: lower deviation ei [um] (k: grades 4 to 7)
    "k": [0, 1, 1, 1, 2, 2, 2], "m": [2, 4, 6, 7, 8, 9, 11], "n": [4, 8, 10, 12, 15, 17, 20],
    "p": [6, 12, 15, 18, 22, 26, 32],
}


@dataclass(frozen=True)
class Stack:
    nominal: float
    worst: float  # +/- worst case
    rss: float  # +/- statistical

    @property
    def worst_range(self) -> tuple:
        return self.nominal - self.worst, self.nominal + self.worst

    @property
    def rss_range(self) -> tuple:
        return self.nominal - self.rss, self.nominal + self.rss


def stack(dimensions) -> Stack:
    """Tolerance stack from (signed size, +/- tolerance) pairs, all in the same unit."""
    dims = [(float(x), abs(float(t))) for x, t in dimensions]
    if not dims:
        raise ValueError("give at least one dimension")
    return Stack(sum(x for x, _ in dims), sum(t for _, t in dims), math.hypot(*(t for _, t in dims)))


@dataclass(frozen=True)
class Fit:
    hole: tuple  # (lower, upper) deviation [um]
    shaft: tuple  # (lower, upper) deviation [um]

    @property
    def clearance(self) -> tuple:
        """(smallest, largest) clearance [um]; negative means interference."""
        return self.hole[0] - self.shaft[1], self.hole[1] - self.shaft[0]

    @property
    def kind(self) -> str:
        low, high = self.clearance
        return "clearance" if low >= 0 else "interference" if high <= 0 else "transition"


def shaft_limits(diameter: float, code: str) -> tuple:
    """(lower, upper) deviation [um] of a shaft such as 'g6'; diameter in mm."""
    i, letter, grade = _size(diameter), code[0], int(code[1:])
    if grade not in _IT:
        raise ValueError(f"grade {grade} not in the table; use one of {list(_IT)}")
    if letter in _UPPER:
        return _UPPER[letter][i] - _IT[grade][i], _UPPER[letter][i]
    if letter in _LOWER:
        if letter == "k" and grade > 7:
            raise ValueError("k is tabulated here for grades up to 7")
        return _LOWER[letter][i], _LOWER[letter][i] + _IT[grade][i]
    raise ValueError(f"shaft {code!r} is not in the table")


def fit(diameter: float, code: str) -> Fit:
    """Limits of a hole-basis fit such as 'H7/g6'; diameter in mm."""
    hole, shaft = code.split("/")
    if hole[0] != "H" or int(hole[1:]) not in _IT:
        raise ValueError("only hole-basis fits with H5 to H9 are supported")
    return Fit((0, _IT[int(hole[1:])][_size(diameter)]), shaft_limits(diameter, shaft))


def true_position(dx: float, dy: float) -> float:
    """Position error as a diameter, to compare with the tolerance on the drawing."""
    return 2 * math.hypot(dx, dy)


def _size(diameter: float) -> int:
    if not 0 < diameter <= _SIZES[-1]:
        raise ValueError("diameter must be above 0 and up to 80 mm")
    return next(i for i, top in enumerate(_SIZES) if diameter <= top)

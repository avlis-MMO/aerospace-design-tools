"""Margin of safety, in the form used by ECSS-E-ST-32-10C and most space programmes.

    MoS = allowable / (applied x FOS) - 1

A margin of zero or more passes. Typical factors of safety (ECSS-E-ST-32-10C,
verification by test on a qualification model): yield 1.1, ultimate 1.25.
Programmes often add a design factor (e.g. 1.25 for early design) on top.
Always check the factors your own programme specifies.
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class Margin:
    label: str
    applied: float
    allowable: float
    factor: float  # product of all factors applied to the load
    mos: float

    @property
    def passes(self) -> bool:
        return self.mos >= 0

    def __str__(self) -> str:
        status = "OK" if self.passes else "FAIL"
        return f"{self.label:<20} MoS = {self.mos:+.2f}  [{status}]"


def margin_of_safety(applied: float, allowable: float, fos: float = 1.0,
                     design_factor: float = 1.0, label: str = "") -> Margin:
    """Margin of safety for one failure mode. Loads and allowables in the same unit."""
    if applied <= 0:
        raise ValueError("applied load must be positive (use magnitudes)")
    if allowable <= 0 or fos <= 0 or design_factor <= 0:
        raise ValueError("allowable and factors must be positive")
    factor = fos * design_factor
    return Margin(label, applied, allowable, factor, allowable / (applied * factor) - 1)

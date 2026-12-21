"""Mass budget with maturity margins and centre of gravity.

Margin philosophy (ESA, as used in CDF/assessment studies):
  equipment maturity margin, applied per item:
      off-the-shelf  5 %   (flown, unchanged)
      modified      10 %   (exists, needs changes)
      new           20 %   (new design)
  system margin, applied to the total with equipment margins:  20 %

CubeSat mass limits (CubeSat Design Specification rev 14):
  1U 2.00 kg, 1.5U 3.00, 2U 4.00, 3U 6.00, 6U 12.00, 12U 24.00 kg.
  Your launch deployer's own specification overrides these.
"""
from dataclasses import dataclass, field

MATURITY_MARGIN = {"off-the-shelf": 0.05, "modified": 0.10, "new": 0.20}
CUBESAT_MASS_LIMIT = {"1U": 2.0, "1.5U": 3.0, "2U": 4.0, "3U": 6.0, "6U": 12.0, "12U": 24.0}


@dataclass(frozen=True)
class Item:
    name: str
    subsystem: str
    unit_mass: float  # kg
    quantity: int = 1
    maturity: str = "new"
    position: tuple = (0.0, 0.0, 0.0)  # centre of mass in the body frame [m]

    def __post_init__(self):
        if self.maturity not in MATURITY_MARGIN:
            raise ValueError(f"maturity must be one of {list(MATURITY_MARGIN)}")
        if self.unit_mass < 0 or self.quantity < 1:
            raise ValueError("mass must be >= 0 and quantity >= 1")

    @property
    def basic(self) -> float:
        return self.unit_mass * self.quantity

    @property
    def with_margin(self) -> float:
        return self.basic * (1 + MATURITY_MARGIN[self.maturity])


@dataclass
class MassBudget:
    items: list = field(default_factory=list)
    system_margin: float = 0.20

    def add(self, *items: Item) -> "MassBudget":
        self.items.extend(items)
        return self

    def by_subsystem(self) -> dict:
        out: dict = {}
        for it in self.items:
            basic, marg = out.get(it.subsystem, (0.0, 0.0))
            out[it.subsystem] = (basic + it.basic, marg + it.with_margin)
        return out

    @property
    def basic(self) -> float:
        return sum(it.basic for it in self.items)

    @property
    def with_equipment_margin(self) -> float:
        return sum(it.with_margin for it in self.items)

    @property
    def total(self) -> float:
        """Nominal total: equipment margins plus system margin."""
        return self.with_equipment_margin * (1 + self.system_margin)

    def centre_of_gravity(self) -> tuple:
        """CoG of the basic masses [m]."""
        m = self.basic
        if m == 0:
            raise ValueError("empty budget")
        return tuple(sum(it.basic * it.position[k] for it in self.items) / m for k in range(3))

    def margin_to_limit(self, limit: float) -> float:
        """Spare mass [kg] between the limit and the total with all margins (negative = over)."""
        return limit - self.total

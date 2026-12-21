"""Worked example: mass budget and CoG for a generic 6U CubeSat.

Illustrative masses only, typical of published COTS units, not any real mission.
Axes: origin at the geometric centre, Z along the long (deployment) axis.

Run from the repository root:  python -m examples.cubesat_mass_budget
"""
from aerotools.mass_budget import CUBESAT_MASS_LIMIT, Item, MassBudget

budget = MassBudget(system_margin=0.20).add(
    Item("6U frame", "structure", 1.10, 1, "off-the-shelf", (0, 0, 0)),
    Item("Deployable solar panels", "power", 0.30, 2, "modified", (0, 0, 0.10)),
    Item("Battery pack", "power", 0.50, 1, "off-the-shelf", (0, 0.02, -0.12)),
    Item("EPS board", "power", 0.15, 1, "off-the-shelf", (0, 0.02, -0.08)),
    Item("OBC", "avionics", 0.10, 1, "off-the-shelf", (0, 0.02, -0.05)),
    Item("UHF transceiver + antenna", "comms", 0.25, 1, "off-the-shelf", (0, 0.02, -0.15)),
    Item("S-band transmitter", "comms", 0.30, 1, "modified", (0, -0.02, -0.02)),
    Item("ADCS unit", "ADCS", 1.10, 1, "off-the-shelf", (0, -0.02, -0.10)),
    Item("Payload camera", "payload", 2.20, 1, "new", (0, 0, 0.12)),
    Item("Payload electronics", "payload", 0.40, 1, "new", (0, -0.02, 0.05)),
    Item("Harness", "harness", 0.35, 1, "new", (0, 0, 0)),
    Item("Brackets and fasteners", "structure", 0.30, 1, "new", (0, 0, 0)),
)


def main() -> None:
    print(f"{'Subsystem':<12}{'Basic (kg)':>11}{'+ maturity (kg)':>17}")
    for name, (basic, marg) in budget.by_subsystem().items():
        print(f"{name:<12}{basic:>11.2f}{marg:>17.2f}")
    limit = CUBESAT_MASS_LIMIT["6U"]
    print(f"\nBasic total               {budget.basic:6.2f} kg")
    print(f"With equipment margins    {budget.with_equipment_margin:6.2f} kg")
    print(f"With 20 % system margin   {budget.total:6.2f} kg  (6U limit {limit:.2f} kg)")
    spare = budget.margin_to_limit(limit)
    print(f"Spare against limit       {spare:+6.2f} kg  [{'OK' if spare >= 0 else 'OVER'}]")
    x, y, z = budget.centre_of_gravity()
    print(f"\nCoG from geometric centre: x {x*1e3:+.0f} mm, y {y*1e3:+.0f} mm, z {z*1e3:+.0f} mm"
          "\n(CDS limits for 6U: check your deployer spec, typically within 2 cm in X/Y and 4.5 cm in Z)")


if __name__ == "__main__":
    main()

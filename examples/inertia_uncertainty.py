"""Worked example: moments of inertia about the CoG and their uncertainty.

Default data: MinXSS 3U (examples/data/minxss_3u.csv). Masses are from the paper;
positions, box sizes and margins are ASSUMED, so the result shows the method and is
not the real spacecraft's inertia. The structure is treated as a solid uniform box.

Run from the repository root:
    python -m examples.inertia_uncertainty
    python -m examples.inertia_uncertainty my_parts.csv --mode uniform
"""
import argparse
from pathlib import Path

import numpy as np

from aerotools import cog_uncertainty as cu, inertia

DEFAULT = Path(__file__).resolve().parent / "data" / "minxss_3u.csv"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="?", default=DEFAULT)
    ap.add_argument("--mode", choices=["symmetric", "uniform", "growth"], default="symmetric")
    ap.add_argument("--n", type=int, default=50_000)
    args = ap.parse_args()

    comps = cu.load_csv(args.csv)
    points = [c.name for c in comps if not c.own_second_moment.any()]
    if points:
        print(f"Warning: no size or inertia for {', '.join(points)}: treated as point masses, "
              "so inertia is underestimated.\n")
    g = 1e3  # print in 1e-3 kg m^2
    nom = inertia.inertia_tensor(comps) * g
    sig = inertia.analytical_sigma(comps, args.mode) * g
    mc = inertia.monte_carlo(comps, args.n, args.mode) * g
    lo, hi = (b * g for b in inertia.mass_only_bounds(comps, args.mode))

    print(f"Inertia about the spacecraft CoG, CAD axes [1e-3 kg m^2], mass model: {args.mode}\n")
    print(f"{'Term':<6}{'Nominal':>9}{'Analytical 3σ':>15}{'MC mean':>9}{'MC 3σ':>8}{'Mass-only bounds':>20}")
    for name, (i, j) in inertia.TERMS.items():
        s = mc[:, i, j]
        bounds = f"{lo[i]:>9.2f} to {hi[i]:>6.2f}" if i == j else ""
        print(f"{name:<6}{nom[i, j]:>9.2f}{3*sig[i, j]:>15.2f}{s.mean():>9.2f}{3*s.std():>8.2f}{bounds:>20}")
    vals, vecs = inertia.principal(nom)
    print("\nPrincipal moments: " + ", ".join(f"{v:.2f}" for v in vals))
    tilt = np.degrees(np.arccos(min(1.0, np.abs(vecs[2]).max())))
    print(f"Principal axis closest to Z is tilted {tilt:.1f} deg from it")


if __name__ == "__main__":
    main()

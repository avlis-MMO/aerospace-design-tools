"""Worked example: CoG uncertainty of a generic 6U CubeSat.

Components are read from a CSV you can edit in Excel:
    examples/data/cubesat_6u_components.csv
(illustrative values, not a real mission). Origin at the geometric centre,
Z along the long axis, all positions in mm.

The example requirement box (+/-20 mm in X and Y, +/-45 mm in Z) is only an
illustration: use your deployer's or launcher's specification.

Run from the repository root:
    python -m examples.cog_uncertainty_6u
    python -m examples.cog_uncertainty_6u my_parts.csv --mode growth --req 20 20 45
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from aerotools import cog_uncertainty as cu

HERE = Path(__file__).resolve().parent
DEFAULT_CSV = HERE / "data" / "cubesat_6u_components.csv"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="?", default=DEFAULT_CSV, help="components CSV")
    ap.add_argument("--mode", choices=["symmetric", "uniform", "growth"], default="symmetric")
    ap.add_argument("--n", type=int, default=100_000, help="Monte Carlo samples")
    ap.add_argument("--req", type=float, nargs=3, default=(20, 20, 45),
                    metavar=("X", "Y", "Z"), help="allowed CoG offset from origin, mm")
    args = ap.parse_args()

    comps = cu.load_csv(args.csv)
    mm = 1e3
    total = sum(c.mass for c in comps)
    cog = cu.nominal_cog(comps)
    wc = cu.worst_case(comps, args.mode)
    sig = cu.analytical_sigma(comps, args.mode)
    amean = cu.analytical_mean(comps, args.mode)
    mc = cu.monte_carlo(comps, args.n, args.mode)
    req = np.array(args.req) / mm

    print(f"{len(comps)} components, {total:.2f} kg nominal, mass model: {args.mode}\n")
    print(f"{'Axis':<5}{'Nominal':>9}{'Worst case range':>22}{'Analytical mean ±3σ':>22}"
          f"{'MC mean':>9}{'MC ±3σ':>9}{'MC 99.73 % range':>22}{'Req':>7}")
    for k, a in enumerate(cu.AXES):
        lo, hi = np.percentile(mc[:, k], [0.135, 99.865])
        print(f"{a.upper():<5}{cog[k]*mm:>+8.1f} {wc[a][0]*mm:>+10.1f} to {wc[a][1]*mm:>+6.1f}"
              f"{amean[k]*mm:>+12.1f} ±{3*sig[k]*mm:>4.1f}   {mc[:, k].mean()*mm:>+8.1f}{3*mc[:, k].std()*mm:>9.1f}"
              f"{lo*mm:>+11.1f} to {hi*mm:>+6.1f}{args.req[k]:>6.0f}")
    p_out = cu.probability_outside(mc, (0, 0, 0), req)
    print(f"\nAll values in mm. Probability the CoG breaks the requirement box: {p_out:.2%}")

    # Who drives the uncertainty? Contribution of each component to sigma^2, per axis.
    m = np.array([c.mass for c in comps])
    p = np.array([c.position for c in comps])
    marg = np.array([c.margin for c in comps])
    tol = np.array([c.tol for c in comps])
    sm = {"symmetric": marg * m / 3, "uniform": marg * m / np.sqrt(3), "growth": marg * m / np.sqrt(12)}[args.mode]
    contrib = ((p - cog) / total) ** 2 * sm[:, None] ** 2 + (m / total)[:, None] ** 2 * (tol / 3) ** 2
    share = contrib / contrib.sum(0)
    print("\nBiggest contributors to the CoG uncertainty (share of variance):")
    for k, a in enumerate(cu.AXES):
        top = np.argsort(share[:, k])[::-1][:3]
        print(f"  {a.upper()}: " + ", ".join(f"{comps[i].name} {share[i, k]:.0%}" for i in top))

    plot(mc, cog, req, args.mode)


def plot(mc, cog, req, mode) -> None:
    mm = 1e3
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6))
    sub = mc[:: max(1, len(mc) // 5000)] * mm  # plot 5000 points, enough to see the cloud
    for ax, (i, j) in zip(axes, [(0, 1), (0, 2)]):
        ax.scatter(sub[:, i], sub[:, j], s=2, alpha=0.25, color="#1f5fa8", label="Monte Carlo CoG")
        ax.plot(cog[i] * mm, cog[j] * mm, "o", color="#c0392b", label="Nominal CoG")
        ax.add_patch(plt.Rectangle((-req[i] * mm, -req[j] * mm), 2 * req[i] * mm, 2 * req[j] * mm,
                                   fill=False, ls="--", color="0.3", label="Requirement box"))
        ax.set(xlabel=f"{'XYZ'[i]} [mm]", ylabel=f"{'XYZ'[j]} [mm]", aspect="equal")
        lim_i = max(req[i] * mm * 1.25, np.abs(sub[:, i]).max() * 1.1)
        lim_j = max(req[j] * mm * 1.25, np.abs(sub[:, j]).max() * 1.1)
        ax.set_xlim(-lim_i, lim_i)
        ax.set_ylim(-lim_j, lim_j)
        ax.grid(alpha=0.25)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, markerscale=3)
    fig.suptitle(f"Spacecraft CoG uncertainty, {len(mc):,} Monte Carlo samples ({mode} mass model)")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    out = HERE.parent / "docs" / "cog_uncertainty.png"
    fig.savefig(out, dpi=150)
    print(f"\nPlot saved to docs/{out.name}")


if __name__ == "__main__":
    main()

"""Worked example: sizing an aluminium tube strut for a CubeSat deployable.

Scenario: a 300 mm strut, fixed at the base and pinned at the tip, sees 1200 N
axial compression at qualification (quasi-static launch load, already scaled).
Find the lightest standard 7075-T6 tube with a positive margin.

Run from the repository root:  python -m examples.cubesat_strut
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from aerotools import sections, buckling, margins

E, SY, RHO = 71.0e9, 503e6, 2810  # Al 7075-T6: Pa, Pa, kg/m^3
LENGTH, LOAD = 0.300, 1200.0  # m, N
FOS_ULT, DESIGN_FACTOR = 1.25, 1.25  # ECSS ultimate, early-design factor
END = "fixed-pinned"

CANDIDATES = [(6e-3, 0.5e-3), (8e-3, 0.5e-3), (8e-3, 1.0e-3), (10e-3, 0.5e-3), (10e-3, 1.0e-3)]


def main() -> None:
    print(f"Strut {LENGTH*1e3:.0f} mm, {END}, load {LOAD:.0f} N, "
          f"FOS {FOS_ULT} x design {DESIGN_FACTOR}\n")
    print(f"{'Tube (mm)':<12}{'Mass (g)':>9}{'KL/r':>7}{'Regime':>9}{'P_cr (N)':>10}{'MoS':>8}")
    best = None
    for d, t in CANDIDATES:
        s = sections.tube(d, t)
        r = buckling.critical_load(s, LENGTH, E, SY, END)
        m = margins.margin_of_safety(LOAD, r.critical_load, FOS_ULT, DESIGN_FACTOR)
        mass = s.area * LENGTH * RHO * 1e3
        print(f"{d*1e3:.0f} x {t*1e3:.1f}{'':<5}{mass:>9.1f}{r.slenderness:>7.0f}"
              f"{r.regime:>9}{r.critical_load:>10.0f}{m.mos:>+8.2f}")
        if m.passes and (best is None or mass < best[0]):
            best = (mass, d, t)
    if best:
        print(f"\nLightest passing tube: {best[1]*1e3:.0f} x {best[2]*1e3:.1f} mm, {best[0]:.1f} g")
    plot_curve()


def plot_curve() -> None:
    """Euler and Johnson curves for 7075-T6, saved to docs/buckling_curve.png."""
    slender = np.linspace(5, 200, 400)
    transition = np.sqrt(2 * np.pi**2 * E / SY)
    euler = np.pi**2 * E / slender**2
    johnson = SY - SY**2 / (4 * np.pi**2 * E) * slender**2
    design = np.where(slender < transition, johnson, euler)

    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(slender, np.minimum(euler, SY * 1.6) / 1e6, "--", color="0.6", label="Euler (unbounded)")
    ax.plot(slender, design / 1e6, lw=2.2, color="#1f5fa8", label="Design curve (Johnson + Euler)")
    ax.axvline(transition, color="#c0392b", lw=1, ls=":")
    ax.text(transition + 3, SY / 1e6 * 0.9, f"transition KL/r = {transition:.0f}", color="#c0392b")
    ax.axhline(SY / 1e6, color="0.3", lw=0.8)
    ax.set(xlabel="Slenderness KL/r [-]", ylabel="Critical stress [MPa]",
           title="Column buckling, Al 7075-T6", ylim=(0, SY / 1e6 * 1.15))
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    out = Path(__file__).resolve().parent.parent / "docs" / "buckling_curve.png"
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"Plot saved to {out.relative_to(out.parent.parent)}")


if __name__ == "__main__":
    main()

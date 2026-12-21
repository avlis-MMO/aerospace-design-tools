"""Worked example: sizing a cantilever sensor boom for stiffness and strength.

A 250 mm aluminium 6061-T6 tube boom carries a 0.1 kg sensor at its tip.
Example requirements:
  - first natural frequency above 100 Hz (stowed or deployed, as the mission requires)
  - positive yield margin at 20 g quasi-static, FOS 1.1 x design factor 1.25

Stiffness usually drives this kind of part: the frequency check fails long
before the stress check does.

Run from the repository root:  python -m examples.sensor_boom
"""
from aerotools import sections, beams, margins

E, SY, RHO = 68.9e9, 276e6, 2700  # 6061-T6
L, TIP, QSL, G = 0.25, 0.10, 20.0, 9.81
F_REQ = 100.0

CANDIDATES = [(12e-3, 1e-3), (16e-3, 1e-3), (20e-3, 1e-3), (20e-3, 2e-3), (25e-3, 1e-3), (30e-3, 1e-3)]


def main() -> None:
    best = None
    print(f"{'Tube (mm)':<12}{'Mass (g)':>9}{'f1 (Hz)':>9}{'Tip defl (mm)':>15}{'Stress (MPa)':>14}{'MoS yield':>11}")
    for d, t in CANDIDATES:
        s = sections.tube(d, t)
        f1 = beams.natural_frequency("cantilever", s, L, E, RHO, tip_mass=TIP)
        tip = beams.bending("cantilever-tip", s, L, E, TIP * QSL * G)
        own = beams.bending("cantilever-uniform", s, L, E, RHO * s.area * QSL * G)
        stress = tip.stress + own.stress  # linear: superpose the two load cases
        mos = margins.margin_of_safety(stress, SY, fos=1.1, design_factor=1.25).mos
        flag = "" if f1 >= F_REQ else "  < f_req"
        print(f"{d*1e3:.0f} x {t*1e3:.0f}{'':<6}{s.area*L*RHO*1e3:>9.1f}{f1:>9.0f}"
              f"{(tip.deflection + own.deflection)*1e3:>15.2f}{stress/1e6:>14.1f}{mos:>+11.2f}{flag}")
        mass = s.area * L * RHO
        if f1 >= F_REQ and mos >= 0 and (best is None or mass < best[0]):
            best = (mass, d, t)
    if best:
        print(f"\nLightest tube meeting both: {best[1]*1e3:.0f} x {best[2]*1e3:.0f} mm, {best[0]*1e3:.1f} g")


if __name__ == "__main__":
    main()

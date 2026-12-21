"""Worked example: bolts for an equipment bracket on a satellite panel.

A 1.5 kg unit sits on a bracket held by 4 stainless (A4-80) bolts into an
aluminium panel, grip 6 mm. Its centre of gravity is 40 mm above the
interface; the bolts are 60 mm apart. Design load case: 20 g normal to the
panel and 20 g in-plane at the same time (a conservative quasi-static case).

Free-body split (rigid bracket):
  in-plane force F -> shear F / 4 per bolt
  normal force  F -> tension F / 4 per bolt
  in-plane F at height h -> moment F h, taken by the 2 bolts on one side at
                            arm s: extra tension F h / (2 s) per bolt

Run from the repository root:  python -m examples.bracket_bolts
"""
from aerotools import bolts

G = 9.81
MASS, QSL, H, S = 1.5, 20.0, 0.040, 0.060

F = MASS * QSL * G
AXIAL = F / 4 + F * H / (2 * S)
SHEAR = F / 4


def main() -> None:
    print(f"Per-bolt design loads: axial {AXIAL:.0f} N, shear {SHEAR:.0f} N\n")
    print(f"{'Bolt':<6}{'Torque':>8}{'Fp min':>9}{'Fp max':>9}{'n*Phi':>7}"
          f"{'Yield':>8}{'Gap':>8}{'Slip':>8}")
    for size in ("M3", "M4", "M5"):
        trial = bolts.BoltJoint(size, "A4-80", grip=0.006, plate_e=71e9, torque=1.0)
        torque = round(trial.max_torque() * 0.95, 1)  # a round value just under the limit
        no_loss = bolts.BoltJoint(size, "A4-80", grip=0.006, plate_e=71e9, torque=torque)
        j = bolts.BoltJoint(size, "A4-80", grip=0.006, plate_e=71e9, torque=torque,
                            preload_loss=0.05 * no_loss.preload_min)  # ~5 % embedding loss
        m = j.margins(axial=AXIAL, shear=SHEAR)
        print(f"{size:<6}{torque:>6.1f}Nm{j.preload_min:>9.0f}{j.preload_max:>9.0f}"
              f"{j.load_factor:>7.2f}{m['bolt yield']:>+8.2f}{m['gapping']:>+8.2f}{m['slip']:>+8.2f}")
    print("\nAll margins >= 0 pass. Tightening torque is set so von Mises at max preload"
          "\nstays below 90 % of yield, so the 'tightening' check passes by construction.")


if __name__ == "__main__":
    main()

# aerospace-design-tools

Small, tested Python tools for the hand calculations a spacecraft mechanical designer does
every week: sizing struts, checking margins, budgeting mass. Every formula is written out in the
code, checked against hand calculations in `tests/`, and shown in a worked example.

> Built by Gonçalo Silva, spacecraft design engineer. These are personal tools written in my own
> time on public textbook methods. No employer data or project information is used.

![Column buckling curve for Al 7075-T6](docs/buckling_curve.png)

## What's in it

| Module | What it does | Status |
|---|---|---|
| `aerotools.sections` | Area, second moment and radius of gyration for rod, tube, rectangle and square tube | ✅ |
| `aerotools.buckling` | Column buckling: Euler for slender columns, Johnson parabola for short ones, end conditions with theoretical and design K factors | ✅ |
| `aerotools.margins` | Margin of safety, `MoS = allowable / (applied × FOS) − 1`, ECSS-E-ST-32-10 style | ✅ |
| Bolted joints | Preload, joint stiffness, separation and slip margins (VDI 2230 / ECSS-E-HB-32-23 approach) | 🔜 next |
| CubeSat mass budget | Subsystem budget with maturity margins (ECSS-E-ST-10-24 / ESA margin philosophy) | 🔜 |
| Beam bending | Deflection and stress for standard load cases | 🔜 |

## Worked example: CubeSat deployable strut

A 300 mm aluminium 7075-T6 strut, fixed at the base and pinned at the tip, carrying 1200 N at
qualification, with ultimate FOS 1.25 and an early-design factor of 1.25.

```
$ python -m examples.cubesat_strut

Tube (mm)    Mass (g)   KL/r   Regime  P_cr (N)     MoS
6 x 0.5           7.3    123    Euler       401   -0.79
8 x 0.5           9.9     90    Euler      1012   -0.46
8 x 1.0          18.5     96    Euler      1672   -0.11
10 x 0.5         12.6     71    Euler      2054   +0.10
10 x 1.0         23.8     75    Euler      3526   +0.88

Lightest passing tube: 10 x 0.5 mm, 12.6 g
```

**Takeaway:** for buckling, diameter beats wall thickness. The 10 × 0.5 tube passes at 12.6 g, while
the 8 × 1.0 tube is heavier (18.5 g) and still fails, because for a thin tube the second moment of area
grows roughly with diameter cubed (I ≈ π d³ t / 8) while mass grows only linearly with diameter.

## Theory

| | Formula |
|---|---|
| Euler critical stress | σ_cr = π²E / (KL/r)² |
| Transition slenderness | (KL/r)_t = √(2π²E / σ_y) |
| Johnson (KL/r < transition) | σ_cr = σ_y − σ_y² (KL/r)² / (4π²E) |
| Margin of safety | MoS = allowable / (applied × FOS × design factor) − 1 |

Both curves meet at σ_y / 2 at the transition slenderness; there is a test that checks this.

## Limits (read before using)

- Straight, centrally loaded columns only. No eccentricity, initial bow or combined bending.
- Global buckling only. **Thin-walled tubes can fail first by local (shell) buckling or crippling**;
  check D/t separately (e.g. NASA SP-8007).
- Material values are typical handbook values. Use your programme's allowables (MMPDS A/B-basis).
- Factors of safety vary by programme and verification approach. Use the ones you are given.

## Run it

```bash
pip install -r requirements.txt
python -m pytest            # 8 tests
python -m examples.cubesat_strut
```

## References

- ECSS-E-ST-32-10C Rev.2, *Structural factors of safety for spaceflight hardware*
- Bruhn, *Analysis and Design of Flight Vehicle Structures*, ch. C2
- Shigley, *Mechanical Engineering Design*, ch. 4 (columns)

MIT licence.

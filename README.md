# aerospace-design-tools

Small, tested Python tools for the hand calculations a spacecraft mechanical designer does
every week: sizing struts and booms, checking bolted joints, tracking mass. Every formula is
written out in the code and tested, and the main ones are compared with results published by others
(NASA, ECSS, Bossard, SolidWorks and more).

> Built by Gonçalo Silva, spacecraft design engineer. These are personal tools written in my own
> time on public textbook methods. No employer data or project information is used.

![Column buckling curve for Al 7075-T6](docs/buckling_curve.png)

## Modules

| Module | What it does |
|---|---|
| `aerotools.sections` | Area, second moments, radius of gyration and section modulus for rod, tube, rectangle and square tube |
| `aerotools.buckling` | Column buckling: Euler for slender columns, Johnson parabola for short ones, theoretical and design K factors |
| `aerotools.beams` | Max moment, shear, stress and deflection for six standard beam cases; first natural frequency, including a cantilever with a tip mass |
| `aerotools.bolts` | Preloaded bolted joints: torque-preload with friction and torque scatter, bolt and joint stiffness, load factor, tightening, yield, ultimate, gapping and slip margins |
| `aerotools.mass_budget` | Mass budget with ESA maturity margins (5 / 10 / 20 %) and system margin, CubeSat limits, centre of gravity |
| `aerotools.cog_uncertainty` | Spacecraft centre-of-gravity uncertainty from component mass margins and position tolerances: worst case, analytical 3σ (RSS) and Monte Carlo, probability of breaking a CoG requirement, components read from a CSV/Excel sheet |
| `aerotools.inertia` | Inertia tensor about the spacecraft CoG, principal axes, and their uncertainty from mass margins: analytical 3σ, Monte Carlo and mass-only bounds |
| `aerotools.vibration` | Natural frequency of one mass and of flat plates (PCBs), Miles' equation, overall level of a PSD profile, sine displacement |
| `aerotools.mechanisms` | Helical springs, parallel-blade flexures, strips rolled on a drum, required actuation force to ECSS-E-ST-33-01C |
| `aerotools.threads` | Pull-out of tapped holes, bearing and shear-out near an edge, Kt of a hole, thread and clearance hole table |
| `aerotools.tolerances` | Worst-case and RSS stacks, ISO 286 fits up to 80 mm, true position |
| `aerotools.thermal` | Expansion, mismatch stress, conduction, temperature of a plate in sunlight |
| `aerotools.orbit_power` | Eclipse time, sun-synchronous tilt, array power and battery size for a first power budget |
| `aerotools.margins` | Margin of safety, `MoS = allowable / (applied × FOS × design factor) − 1`, ECSS-E-ST-32-10 style |

## Compared with published results

`python -m examples.validation` solves cases published by others. The same cases run as tests, so a
change that breaks one of them is caught. Links to every source are in `examples/validation.py`.

```
Case                                  Published  aerotools  Unit      Diff  Source
Bolt M12 8.8: preload at 93 Nm             41.9     41.067  kN       -2.0%  Bossard T-053, VDI 2230:2015
Bolt M12 8.8: use of yield                  0.9    0.88142  -        -2.1%  Bossard T-053, VDI 2230:2015
Column buckling, 10 x 20 mm steel        3289.9     3289.9  N        -0.0%  Byjus, solved exercise
Cantilever, first frequency              181.17     181.28  Hz       +0.1%  SolidWorks verification problem
Mass on a spring                          6.637     6.6339  Hz       -0.0%  STAAD.Pro verification problem
Steel plate, first frequency               5.94     5.9408  Hz       +0.0%  SolidWorks, after Leissa NASA SP-160
Circuit board, first frequency            613.7     613.16  Hz       -0.1%  Tom Irvine, enDAQ
Random vibration, Miles                   7.109     7.1092  g rms    +0.0%  Machine Design, vibration guide part II
GEVS acceptance profile                      10     9.9954  g rms    -0.0%  NASA GSFC-STD-7000B, table 2.4-3
GEVS qualification profile                 14.1     14.136  g rms    +0.3%  NASA GSFC-STD-7000B, table 2.4-3
Spring rate                                14.8     14.752  N/mm     -0.3%  Cambridge University, spring example
Spring stress at 560 N                      625     623.89  MPa      -0.2%  Cambridge University, spring example
Black plate in sunlight                     394     394.04  K        +0.0%  NASA Glenn, flat plate in low Earth orbit
Orbit period, 705 km                       98.9     98.878  min      -0.0%  NASA EOS, orbit at 705 km
Sun-synchronous tilt, 705 km               98.2     98.208  deg      +0.0%  NASA EOS, orbit at 705 km
Hole in a plate, Kt at d/W = 0.5          2.125     2.1559  -        +1.5%  Heywood's formula, another fit to the same data
```

The ISO 286 shaft limits, ISO 273 clearance holes and tap drills are also tested against published
tables. The two bolt values differ by 2 % because Bossard does not state which clearance hole and
bearing diameters it used; this library uses the medium hole.

This comparison found a real error: the stress while tightening used elastic torsion, while VDI 2230
takes the thread as fully plastic. It overestimated the stress, so the suggested torques were too low.

## Worked examples

Run any of them from the repository root with `python -m examples.<name>`.

### 1. Deployable strut, buckling (`cubesat_strut`)

300 mm 7075-T6 tube, fixed–pinned, 1200 N, FOS 1.25 × design factor 1.25.

```
Tube (mm)    Mass (g)   KL/r   Regime  P_cr (N)     MoS
6 x 0.5           7.3    123    Euler       401   -0.79
8 x 0.5           9.9     90    Euler      1012   -0.46
8 x 1.0          18.5     96    Euler      1672   -0.11
10 x 0.5         12.6     71    Euler      2054   +0.10
10 x 1.0         23.8     75    Euler      3526   +0.88
```

For buckling, diameter beats wall thickness: for a thin tube I ≈ π d³ t / 8, so stiffness grows
roughly with diameter cubed while mass grows only linearly.

### 2. Sensor boom, frequency and strength (`sensor_boom`)

250 mm 6061-T6 cantilever tube with a 0.1 kg tip sensor. Requirement: f1 > 100 Hz and a positive
yield margin at 20 g.

```
Tube (mm)    Mass (g)  f1 (Hz)  Tip defl (mm)  Stress (MPa)  MoS yield
12 x 1           23.3       41           3.06          62.4      +2.22  < f_req
16 x 1           31.8       64           1.25          34.2      +4.88  < f_req
20 x 1           40.3       91           0.63          21.8      +8.20  < f_req
20 x 2           76.3      115           0.41          14.6     +12.73
25 x 1           50.9      127           0.32          14.1     +13.19
30 x 1           61.5      167           0.19          10.0     +19.01
```

Stiffness drives the design: every tube passes on strength, but only the bigger ones reach 100 Hz.
Doubling the wall of the 20 mm tube costs 36 g; going to 25 × 1 mm costs 11 g and does better.

### 3. Bracket bolts (`bracket_bolts`)

1.5 kg unit on a bracket with 4 A4-80 bolts into aluminium, 20 g normal + 20 g in-plane at once.

```
Bolt    Torque   Fp min   Fp max  n*Phi   Yield     Gap    Slip
M3       1.0Nm     1250     2404   0.16   +0.24   +6.24   +1.50
M4       2.2Nm     2088     3999   0.17   +0.31  +11.15   +3.40
M5       4.4Nm     3408     6559   0.17   +0.29  +18.95   +6.40
```

Note how far apart the minimum and maximum preloads are (about 2×) from friction and torque
scatter alone: size gapping and slip on the minimum, bolt strength on the maximum.
Only about 17 % of the external load reaches the bolt; the rest unloads the clamped parts.

### 4. 6U CubeSat mass budget (`cubesat_mass_budget`)

Illustrative COTS masses with ESA maturity margins and a 20 % system margin:
basic 7.35 kg → 8.25 kg with maturity margins → 9.90 kg with system margin, against the 12 kg
CDS limit, plus the centre of gravity offset from the geometric centre.

### 5. CoG uncertainty with Monte Carlo (`cog_uncertainty_6u`)

Every component's mass has a maturity margin and its position a tolerance, so the spacecraft's
CoG is uncertain too. Components come from a CSV you can edit in Excel
(`examples/data/cubesat_6u_components.csv`); the tool compares three methods:

```
Axis   Nominal      Worst case range   Analytical mean ±3σ  MC mean   MC ±3σ      MC 99.73 % range    Req
X        +1.8       -4.0 to   +7.5        +1.8 ± 2.0       +1.8      2.0       -0.1 to   +3.9    20
Y        -2.5       -7.4 to   +2.6        -2.5 ± 1.9       -2.5      1.9       -4.4 to   -0.6    20
Z       +15.4       +1.2 to  +28.9       +15.4 ± 6.7      +15.4      6.7       +8.4 to  +21.8    45

Biggest contributors to the CoG uncertainty (share of variance):
  Z: Payload camera 94%, Harness 2%, ADCS unit 2%
```

![CoG Monte Carlo cloud](docs/cog_uncertainty.png)

- The analytical 3σ and Monte Carlo agree, which validates both.
- Worst case is about twice as wide as 3σ: it stacks every extreme at once.
- With `--mode growth` (masses only grow), the mean CoG itself moves by +2.4 mm in Z, towards the
  new-design payload. A symmetric model would miss that bias.
- One immature item (the payload camera) drives almost all the Z uncertainty: that is where better
  mass data, or a balance mass, pays off.

Use your own parts list: `python -m examples.cog_uncertainty_6u my_parts.csv --mode growth --req 20 20 45`

### 6. 3D CoG cloud of a real CubeSat: MinXSS 3U (`cog_3d_minxss`)

Component CoGs stay fixed (as placed in CAD), only the masses vary within their margins. Masses
come from the MinXSS paper (Mason et al., *J. Spacecraft and Rockets*, 2016, Table 1); positions
are **assumed placeholders** (the paper's text does not give them), so the CoG values below show the
method and are not the real spacecraft's. Margins are hypothetical, set as if at PDR (5 % flown COTS,
10 % CU heritage boards, 20 % new designs). Envelope and CoG limits from CDS Rev 14.1 (3U).

```
Axis   Nominal   Analytical mean ±3σ  MC mean  MC ±3σ      MC 99.73 % range      Worst case range  CDS limit
X        +4.73         +4.73 ± 0.47    +4.73    0.47      +4.25 to  +5.18      +3.93 to  +5.53       20
Y        -0.85         -0.85 ± 0.43    -0.85    0.43      -1.27 to  -0.42      -1.44 to  -0.32       20
Z       -19.93        -19.93 ± 3.83   -19.93    3.82     -23.79 to -16.19     -26.64 to -13.43       70

Inside the 3σ ellipsoid: 97.0% of samples (theory for 3D normal: 97.1%)
```

![MinXSS CoG cloud](docs/minxss_cog_3d.png)

The cloud is a thin needle along Z: the components are spread along the long axis, so mass
changes move the CoG mostly along it. `docs/minxss_cog_3d.html` is an interactive version
(rotate and zoom in a browser).

### 7. Moments of inertia and their uncertainty (`inertia_uncertainty`)

Same parts list, plus a box size for each component (or its own inertia read from CAD). When a
mass changes, the part's own inertia scales with it and the spacecraft CoG moves; both are included.
Masses are from the MinXSS paper; **positions, box sizes and margins are assumed**, so this shows the
method, not the real spacecraft's inertia.

```
Inertia about the spacecraft CoG, CAD axes [1e-3 kg m^2]

Term    Nominal  Analytical 3σ  MC mean   MC 3σ    Mass-only bounds
Ixx       39.14           2.27    39.12    2.26     35.15 to  43.07
Iyy       39.16           2.27    39.14    2.26     35.17 to  43.09
Izz        5.22           0.23     5.22    0.23      4.75 to   5.69
Ixy        0.08           0.03     0.08    0.03
Ixz       -2.03           0.25    -2.03    0.25
Iyz        0.63           0.23     0.63    0.23
```

Components are uniform boxes aligned with the CAD axes. Off-diagonal terms are tensor components
(Ixy = −Σ m x y); some CAD tools use the opposite sign.

## Hand calculations before FEA

These tools are for the stage before a finite element model, and for checking one afterwards:

1. **Size first.** Pick tube diameters, plate thicknesses and bolt sizes in minutes, and compare
   options in a loop, instead of meshing each option.
2. **Find the driver.** The examples show it quickly: frequency, not stress, drives the boom;
   preload scatter, not the external load, drives the bolts.
3. **Check the FEA.** A hand calc within ~10–20 % of the FEA result means the model's units,
   boundary conditions and loads are probably right. A big difference means something is wrong.
4. **Then use FEA** for what hand calcs cannot do: complex geometry, stress concentrations,
   load paths through a whole structure, coupled modes, and final verification.

## Limits (read before using)

- Linear elastic, small deflections, ideal boundary conditions. Real joints are never fully fixed:
  hand-calc frequencies of "fixed" supports are usually optimistic.
- Columns: straight and centrally loaded, global buckling only. Thin-walled tubes can fail first by
  local (shell) buckling or crippling; check D/t separately (e.g. NASA SP-8007).
- Beams: uniform section, no stress concentrations, average shear only.
- Bolts: single bolt, simplified VDI 2230 (no thermal preload change, both clamped parts of the same
  material). Check thread stripping separately with `aerotools.threads`.
  Get load splits from a proper free-body or FEA for
  real hardware.
- Vibration: Miles' equation is for one dominant mode and a flat spectrum around it. A PCB on corner
  screws is softer than the simply supported plate.
- Orbit and power: circular orbit, cylindrical shadow, array always facing the sun, no margin included.
- Material values are typical handbook values. Use your programme's allowables (MMPDS A/B-basis).
- Factors of safety vary by programme and verification approach. Use the ones you are given.

## Run it

```bash
pip install -r requirements.txt
python -m pytest            # 105 tests
python -m examples.cubesat_strut
```

## References

- ECSS-E-ST-32-10C Rev.2, *Structural factors of safety for spaceflight hardware*
- ECSS-E-ST-33-01C Rev.2, *Mechanisms*
- NASA RP-1228, *Fastener Design Manual*; NASA GSFC-STD-7000B (GEVS)
- ECSS-E-HB-32-23A, *Threaded fasteners handbook*; VDI 2230 Part 1
- Mason et al., *MinXSS: A Science-Oriented, University 3U CubeSat*, JSR 53(2), 2016 (arXiv:1508.05354)
- JCGM 100 (GUM) and JCGM 101, *Propagation of distributions using a Monte Carlo method*
- ESA, *Margin philosophy for science assessment studies*; CubeSat Design Specification rev 14
- Bruhn, *Analysis and Design of Flight Vehicle Structures*; Roark's *Formulas for Stress and Strain*
- Shigley, *Mechanical Engineering Design* (columns, bolted joints)

MIT licence.

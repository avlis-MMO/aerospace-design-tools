"""Compare the tools with results published by others.

Each case holds the published number, the same case solved with aerotools, the tolerance the
tests allow, and where the number comes from. `tests/test_published.py` runs every case.

Run from the repository root:  python -m examples.validation
"""
from dataclasses import dataclass
from typing import Callable

from aerotools import (beams, bolts, buckling, mechanisms, orbit_power, sections, thermal,
                       threads, vibration)

INCH, LBF, LBM, PSI = 0.0254, 4.4482216, 0.45359237, 6894.7573
G = 9.80665


@dataclass(frozen=True)
class Case:
    name: str
    published: float
    unit: str
    solve: Callable[[], float]
    source: str
    url: str
    rel: float = 0.005  # allowed relative difference

    @property
    def result(self) -> float:
        return self.solve()

    @property
    def difference(self) -> float:
        return self.result / self.published - 1


def _bossard() -> bolts.BoltJoint:
    """M12 class 8.8, friction 0.14 everywhere, tightened to 93 N m."""
    return bolts.BoltJoint("M12", "8.8", grip=0.02, plate_e=205e9, torque=93.0, torque_scatter=0.0,
                           mu_thread=(0.14, 0.14), mu_head=(0.14, 0.14))


def _solidworks_beam() -> float:
    """6 in cantilever, 0.1 x 0.2 in, bending along the 0.2 in side."""
    s = sections.rectangle(0.1 * INCH, 0.2 * INCH)
    return beams.natural_frequency("cantilever", s, 6 * INCH, 1e7 * PSI, 0.0946239 * LBM / INCH**3)


def _irvine_board() -> float:
    """G10 circuit board 4 x 2 x 0.063 in, 0.113 lbm in total."""
    a, b = 4 * INCH, 2 * INCH
    return vibration.plate_frequency(a, b, 0.063 * INCH, 2.7e6 * PSI, 0.12, 0.113 * LBM / (a * b))


def _solidworks_plate() -> float:
    rho = 115.866 * LBM / INCH**3  # density as printed in the source
    return vibration.plate_frequency(40 * INCH, 40 * INCH, INCH, 3e7 * PSI, 0.3, rho * INCH)


def _gevs(level: float) -> float:
    return vibration.psd_grms([(20, 0.1625 * level), (50, level), (800, level), (2000, 0.1625 * level)])


BOSSARD = ("Bossard T-053, VDI 2230:2015",
           "https://bossard.com.cn/-/media/bossard-group/website/documents/technical-resources/en/f-047-en.pdf")
GEVS = ("NASA GSFC-STD-7000B, table 2.4-3",
        "https://standards.nasa.gov/sites/default/files/standards/GSFC/B/0/gsfc-std-7000b_signature_cycle_04_28_2021_fixed_links.pdf")
EOS = ("NASA EOS, orbit at 705 km", "https://eospso.gsfc.nasa.gov/files/ocp/pdf/Page_339_new.pdf")
SPRING = ("Cambridge University, spring example",
          "https://www-mdp.eng.cam.ac.uk/web/library/enginfo/textbooks_dvd_only/DAN/springs/intro/example.html")

CASES = [
    Case("Bolt M12 8.8: preload at 93 Nm", 41.9, "kN", lambda: _bossard().preload_max / 1e3, *BOSSARD, rel=0.025),
    Case("Bolt M12 8.8: use of yield", 0.90, "-", lambda: _bossard().tightening_stress_utilisation(), *BOSSARD,
         rel=0.025),
    Case("Column buckling, 10 x 20 mm steel", 3289.88, "N",
         lambda: buckling.critical_load(sections.rectangle(0.02, 0.01), 1.0, 200e9, 250e6).critical_load,
         "Byjus, solved exercise",
         "https://byjus.com/question-answer/consider-a-steel-young-s-modulus-e-200-gpa-column-hinged-on-both-sides-its-1"),
    Case("Cantilever, first frequency", 181.17, "Hz", _solidworks_beam, "SolidWorks verification problem",
         "https://help.solidworks.com/2025/English/simconntutorial/Dynamic_Analysis_of_a_Cantilever_Beam.htm"),
    Case("Mass on a spring", 6.637, "Hz",
         lambda: vibration.sdof_frequency(45e3 * LBF / INCH, 10e3 * LBM), "STAAD.Pro verification problem",
         "https://docs.bentley.com/LiveContent/web/STAAD.Pro%20Help-v20/en/GUID-90E51C9A-E909-442F-983C-2240FF9A95AA.html"),
    Case("Steel plate, first frequency", 5.940, "Hz", _solidworks_plate, "SolidWorks, after Leissa NASA SP-160",
         "https://help.solidworks.com/2025/English/simconntutorial/Dynamic_Analysis_of_a_Simply_Supported_Plate.htm"),
    Case("Circuit board, first frequency", 613.7, "Hz", _irvine_board, "Tom Irvine, enDAQ",
         "https://endaq.com/pages/thin-plate-vibration"),
    Case("Random vibration, Miles", 7.109, "g rms", lambda: vibration.miles_grms(3.861, 1 / (2 * 0.012), 0.20),
         "Machine Design, vibration guide part II",
         "https://www.machinedesign.com/3d-printing-cad/fea-and-simulation/article/21818440/designers-guide-to-advanced-vibration-analysis-part-ii"),
    Case("GEVS acceptance profile", 10.0, "g rms", lambda: _gevs(0.08), *GEVS),
    Case("GEVS qualification profile", 14.1, "g rms", lambda: _gevs(0.16), *GEVS),
    Case("Spring rate", 14.8, "N/mm", lambda: mechanisms.spring_rate(0.004, 0.026, 9.75, 79e9) / 1e3, *SPRING),
    Case("Spring stress at 560 N", 625, "MPa",
         lambda: mechanisms.spring_stress(0.004, 0.026, 560, wahl=False) / 1e6, *SPRING),
    Case("Black plate in sunlight", 394, "K", lambda: thermal.sunlit_plate_temperature(1.0, 1.0, flux=1367),
         "NASA Glenn, flat plate in low Earth orbit",
         "https://www.grc.nasa.gov/WWW/K-12/Numbers/Math/Mathematical_Thinking_ppc/estimating_the_temperature.htm"),
    Case("Orbit period, 705 km", 98.9, "min", lambda: orbit_power.period(705e3) / 60, *EOS),
    Case("Sun-synchronous tilt, 705 km", 98.2, "deg", lambda: orbit_power.sun_synchronous_inclination(705e3), *EOS),
    Case("Hole in a plate, Kt at d/W = 0.5", 2 + 0.5**3, "-", lambda: threads.kt_hole_in_plate(5, 10),
         "Heywood's formula, another fit to the same data",
         "https://www.polyu.edu.hk/aae/AAEVirtualLab/modules/fatigue-crack-growth/stress-concentration.html", rel=0.02),
]


def main() -> None:
    print(f"{'Case':<36}{'Published':>11}{'aerotools':>11}  {'Unit':<7}{'Diff':>7}  Source")
    for c in CASES:
        print(f"{c.name:<36}{c.published:>11.5g}{c.result:>11.5g}  {c.unit:<7}{c.difference:>+7.1%}  {c.source}")


if __name__ == "__main__":
    main()

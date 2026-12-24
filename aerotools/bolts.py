"""Preloaded bolted joints: preload scatter, joint stiffness and margins.

Simplified VDI 2230 / ECSS-E-HB-32-23 approach for a single bolt with an axial
load Fa and a shear load Fs acting on the joint.

1. Thread geometry (ISO metric coarse):
       d2 = d - 0.6495 P      (pitch diameter)
       d3 = d - 1.2269 P      (minor diameter)
       As = pi/4 ((d2 + d3)/2)^2   (tensile stress area)

2. Torque-preload relation (VDI 2230):
       T = F (0.16 P + 0.58 d2 mu_th + (D_km / 2) mu_b)
   D_km = mean diameter under the head = (d_w + d_h) / 2.
   Scatter: max preload uses min torque friction and max torque; min preload the reverse.
   Losses (embedding, thermal) are subtracted from the minimum preload.

3. Stiffness and load factor:
       bolt:   1/k_b = sum of segment compliances (head 0.4 d, grip, engaged thread 0.5 d)
       joint:  k_m from the 30 deg cone (Shigley eq. 8-22, both plates same material)
       Phi = k_b / (k_b + k_m), load-introduction factor n (0 < n <= 1)
   Only n * Phi of the external load reaches the bolt; the rest unloads the joint.

4. Margins (ECSS style: factors on the EXTERNAL load, not on preload):
       bolt yield:     MoS = A_s Rp02 / (F_p,max + n Phi Fa FOS_y) - 1
       bolt ultimate:  MoS = A_s Rm   / (F_p,max + n Phi Fa FOS_u) - 1
       gapping:        MoS = F_p,min / ((1 - n Phi) Fa FOS_gap) - 1
       slip:           MoS = mu_s n_int F_clamp,min / (Fs FOS_slip) - 1,
                       F_clamp,min = F_p,min - (1 - n Phi) Fa
   The preload itself is also checked: combined tension + thread torsion
   (von Mises) at max preload must stay below yield. VDI 2230 takes the torsion as fully
   plastic over the section, tau = T_thread / (pi d0^3 / 12), d0 = (d2 + d3) / 2.
"""
from dataclasses import dataclass
import math

# size: (pitch, clearance hole d_h medium, head bearing diameter d_w ISO 4762) [mm]
THREADS = {
    "M3": (0.5, 3.4, 5.5), "M4": (0.7, 4.5, 7.0), "M5": (0.8, 5.5, 8.5),
    "M6": (1.0, 6.6, 10.0), "M8": (1.25, 9.0, 13.0), "M10": (1.5, 11.0, 16.0),
    "M12": (1.75, 13.5, 18.0),
}

# Typical handbook values. Use your programme's allowables.
BOLT_MATERIALS = {
    #           Rp0.2 [Pa], Rm [Pa], E [Pa]
    "A4-80": (600e6, 800e6, 193e9),
    "8.8": (640e6, 800e6, 205e9),
    "12.9": (1100e6, 1220e6, 205e9),
    "Ti6Al4V": (830e6, 900e6, 114e9),
}


@dataclass(frozen=True)
class BoltJoint:
    size: str
    material: str
    grip: float  # clamped length [m]
    plate_e: float  # E of clamped parts [Pa]
    torque: float  # nominal tightening torque [N m]
    torque_scatter: float = 0.10  # +/- fraction (torque wrench accuracy)
    mu_thread: tuple = (0.10, 0.16)  # (min, max) thread friction
    mu_head: tuple = (0.10, 0.16)  # (min, max) under-head friction
    preload_loss: float = 0.0  # embedding + thermal loss [N]
    n_factor: float = 0.5  # load-introduction factor

    def __post_init__(self):
        if self.size not in THREADS:
            raise ValueError(f"unknown size {self.size!r}; use one of {list(THREADS)}")
        if self.material not in BOLT_MATERIALS:
            raise ValueError(f"unknown material {self.material!r}; use one of {list(BOLT_MATERIALS)}")
        if self.grip <= 0 or self.torque <= 0 or not 0 < self.n_factor <= 1:
            raise ValueError("grip and torque must be positive, 0 < n <= 1")

    # --- geometry -------------------------------------------------------
    @property
    def d(self) -> float:
        return float(self.size[1:]) * 1e-3

    @property
    def pitch(self) -> float:
        return THREADS[self.size][0] * 1e-3

    @property
    def d2(self) -> float:
        return self.d - 0.6495 * self.pitch

    @property
    def d3(self) -> float:
        return self.d - 1.2269 * self.pitch

    @property
    def stress_area(self) -> float:
        return math.pi / 4 * ((self.d2 + self.d3) / 2) ** 2

    @property
    def d_km(self) -> float:
        _, dh, dw = THREADS[self.size]
        return (dw + dh) / 2 * 1e-3

    # --- preload ----------------------------------------------------------
    def _k_torque(self, mu_th: float, mu_b: float) -> float:
        """Torque per unit preload [m]: T = F * this."""
        return 0.16 * self.pitch + 0.58 * self.d2 * mu_th + self.d_km / 2 * mu_b

    @property
    def preload_max(self) -> float:
        t_max = self.torque * (1 + self.torque_scatter)
        return t_max / self._k_torque(self.mu_thread[0], self.mu_head[0])

    @property
    def preload_min(self) -> float:
        t_min = self.torque * (1 - self.torque_scatter)
        return t_min / self._k_torque(self.mu_thread[1], self.mu_head[1]) - self.preload_loss

    def tightening_stress_utilisation(self) -> float:
        """Von Mises stress at max preload (tension + thread torsion) / Rp0.2."""
        f = self.preload_max
        d0 = (self.d2 + self.d3) / 2
        t_thread = f * (0.16 * self.pitch + 0.58 * self.d2 * self.mu_thread[0])
        sigma = f / self.stress_area
        tau = t_thread / (math.pi * d0**3 / 12)  # fully plastic torsion, as in VDI 2230
        return math.sqrt(sigma**2 + 3 * tau**2) / BOLT_MATERIALS[self.material][0]

    def max_torque(self, utilisation: float = 0.9) -> float:
        """Highest nominal torque [N m] keeping von Mises at max preload <= utilisation x Rp0.2.

        Utilisation scales linearly with torque, so this is a simple rescale.
        """
        return self.torque * utilisation / self.tightening_stress_utilisation()

    # --- stiffness ------------------------------------------------------------
    @property
    def bolt_stiffness(self) -> float:
        """Grip assumed fully threaded (conservative for gapping and slip)."""
        e = BOLT_MATERIALS[self.material][2]
        a_nom = math.pi * self.d**2 / 4
        a_d3 = math.pi * self.d3**2 / 4
        compliance = (0.4 * self.d / a_nom + self.grip / self.stress_area + 0.5 * self.d / a_d3) / e
        return 1 / compliance

    @property
    def joint_stiffness(self) -> float:
        """30 deg pressure cone, both members same material (Shigley 8-22)."""
        d, l = self.d, self.grip
        tan30 = 0.5774
        return math.pi * tan30 * self.plate_e * d / (
            2 * math.log(5 * (tan30 * l + 0.5 * d) / (tan30 * l + 2.5 * d)))

    @property
    def load_factor(self) -> float:
        """n * Phi: fraction of an external axial load that reaches the bolt."""
        kb, km = self.bolt_stiffness, self.joint_stiffness
        return self.n_factor * kb / (kb + km)

    # --- margins ------------------------------------------------------------
    def margins(self, axial: float = 0.0, shear: float = 0.0, fos_y: float = 1.1,
                fos_u: float = 1.25, fos_gap: float = 1.2, fos_slip: float = 1.2,
                mu_slip: float = 0.2, n_interfaces: int = 1) -> dict:
        """Margins of safety for the joint. Loads in N, as magnitudes (axial = tension)."""
        rp, rm, _ = BOLT_MATERIALS[self.material]
        phi = self.load_factor
        out = {
            # VDI 2230 lets tightening use up to 90 % of yield (von Mises)
            "tightening": 0.9 / self.tightening_stress_utilisation() - 1,
            "bolt yield": rp * self.stress_area / (self.preload_max + phi * axial * fos_y) - 1,
            "bolt ultimate": rm * self.stress_area / (self.preload_max + phi * axial * fos_u) - 1,
        }
        if axial > 0:
            out["gapping"] = self.preload_min / ((1 - phi) * axial * fos_gap) - 1
        if shear > 0:
            clamp = self.preload_min - (1 - phi) * axial
            out["slip"] = mu_slip * n_interfaces * clamp / (shear * fos_slip) - 1
        return out

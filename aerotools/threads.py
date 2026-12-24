"""Threaded holes and local stresses around holes.

Pull-out of a tapped hole (NASA RP-1228): the cylinder at the pitch diameter shears, and only a
third of it is counted, because real threads do not share the load evenly.
    F = pi d2 L tau / 3,     tau = 0.577 x tensile strength (von Mises)

Hole to edge: bearing = F / (d t),  shear-out = F / (2 t (e - d/2)).
    RP-1228 uses e = 2 d as the normal edge distance and 1.5 d as the minimum.

Hole in a plate in tension, stress on the net section:
    Kt = 3 - 3.14 r + 3.667 r^2 - 1.527 r^3,   r = d / W
"""
import math

# ISO metric coarse: pitch, tensile stress area [mm^2], tap drill, clearance holes ISO 273 [mm]
METRIC = {
    #        P     As    tap   fine  medium coarse
    "M1.6": (0.35, 1.27, 1.25, 1.7, 1.8, 2.0), "M2": (0.4, 2.07, 1.6, 2.2, 2.4, 2.6),
    "M2.5": (0.45, 3.39, 2.05, 2.7, 2.9, 3.1), "M3": (0.5, 5.03, 2.5, 3.2, 3.4, 3.6),
    "M4": (0.7, 8.78, 3.3, 4.3, 4.5, 4.8), "M5": (0.8, 14.2, 4.2, 5.3, 5.5, 5.8),
    "M6": (1.0, 20.1, 5.0, 6.4, 6.6, 7.0), "M8": (1.25, 36.6, 6.8, 8.4, 9.0, 10.0),
    "M10": (1.5, 58.0, 8.5, 10.5, 11.0, 12.0), "M12": (1.75, 84.3, 10.2, 13.0, 13.5, 14.5),
}


def pullout_load(size: str, engagement: float, hole_strength: float) -> float:
    """Load [N] that strips the thread of a tapped hole. engagement [m], strength [Pa]."""
    d, pitch = float(size[1:]) * 1e-3, METRIC[size][0] * 1e-3
    return math.pi * (d - 0.6495 * pitch) * engagement * 0.577 * hole_strength / 3


def engagement_for_bolt_failure(size: str, bolt_strength: float, hole_strength: float) -> float:
    """Thread length [m] for which the screw breaks before the hole strips."""
    return bolt_strength * METRIC[size][1] * 1e-6 / pullout_load(size, 1.0, hole_strength)


def bearing_stress(force: float, hole: float, thickness: float) -> float:
    return force / (hole * thickness)


def shear_out_stress(force: float, hole: float, thickness: float, edge: float) -> float:
    """edge = hole centre to free edge, in the direction of the load."""
    if edge <= hole / 2:
        raise ValueError("the hole breaks the edge")
    return force / (2 * thickness * (edge - hole / 2))


def kt_hole_in_plate(hole: float, width: float) -> float:
    """Stress concentration factor on the net-section stress, plate in tension."""
    r = hole / width
    if not 0 <= r < 1:
        raise ValueError("the hole must be smaller than the plate width")
    return 3 - 3.14 * r + 3.667 * r**2 - 1.527 * r**3


def von_mises(sx: float, sy: float = 0.0, txy: float = 0.0) -> float:
    """Plane-stress von Mises stress."""
    return math.sqrt(sx**2 - sx * sy + sy**2 + 3 * txy**2)

"""aerotools: small, tested hand-calculation tools for aerospace structural design."""
from . import sections, buckling, margins, beams, bolts, mass_budget, cog_uncertainty, inertia

__all__ = ["sections", "buckling", "margins", "beams", "bolts", "mass_budget", "cog_uncertainty", "inertia"]
__version__ = "0.3.0"

"""Spacecraft moments of inertia and their uncertainty from component mass margins.

Each component is a uniform rigid part with a fixed CoG p_i and fixed geometry, so when
its mass changes its own inertia scales in proportion.

Second-moment form, which keeps the parallel-axis theorem in one line:
    J_i  = second moment per unit mass of the part about its own CoG
           uniform box a x b x c:  J_i = diag(a^2, b^2, c^2) / 12
    S_c  = sum m_i (r_i r_i^T + J_i),   r_i = p_i - CoG
    I    = trace(S_c) * Identity - S_c

I is the inertia tensor about the spacecraft CoG, in the CAD axes [kg m^2]. Off-diagonal
terms are tensor components, I_xy = -sum(m x y). Some CAD tools report +sum(m x y)
instead: check the sign convention before comparing.

Uncertainty:
- Analytical: dS_c/dm_i = r_i r_i^T + J_i   (the shift of the CoG cancels to first order)
  and dS_c/dp_i = m_i (e r_i^T + r_i e^T), combined as root-sum-square.
- Monte Carlo: the CoG and the tensor are recomputed for every random spacecraft.
- Bounds (mass only): each diagonal term always grows with every mass, so the extremes
  are simply all masses at minimum and all at maximum.
"""
from __future__ import annotations

import numpy as np

from .cog_uncertainty import _arrays, mass_bounds

TERMS = {"Ixx": (0, 0), "Iyy": (1, 1), "Izz": (2, 2), "Ixy": (0, 1), "Ixz": (0, 2), "Iyz": (1, 2)}


def _second_moments(components) -> np.ndarray:
    """J_i of every component, shape (c, 3, 3) [m^2]."""
    return np.array([np.diag(c.own_second_moment) for c in components])


def _to_inertia(s: np.ndarray) -> np.ndarray:
    return np.trace(s, axis1=-2, axis2=-1)[..., None, None] * np.eye(3) - s


def inertia_tensor(components, masses=None) -> np.ndarray:
    """Inertia tensor about the spacecraft CoG, CAD axes [kg m^2]."""
    m, p, _, _ = _arrays(components)
    m = m if masses is None else np.asarray(masses, float)
    r = p - m @ p / m.sum()
    s = np.einsum("c,ci,cj->ij", m, r, r) + np.einsum("c,cij->ij", m, _second_moments(components))
    return _to_inertia(s)


def principal(tensor: np.ndarray) -> tuple:
    """Principal moments (ascending) and their axes (columns)."""
    return np.linalg.eigh(tensor)


def mass_only_bounds(components, mode: str = "symmetric") -> tuple:
    """(min, max) of Ixx, Iyy, Izz over the mass margins. Positions stay nominal."""
    lo, hi = mass_bounds(components, mode)
    return np.diag(inertia_tensor(components, lo)), np.diag(inertia_tensor(components, hi))


def analytical_sigma(components, mode: str = "symmetric") -> np.ndarray:
    """First-order 1-sigma of each tensor term, shape (3, 3) [kg m^2]."""
    m, p, margin, tol = _arrays(components)
    try:
        divisor = {"symmetric": 3.0, "uniform": np.sqrt(3), "growth": np.sqrt(12)}[mode]
    except KeyError:
        raise ValueError("mode must be 'symmetric', 'uniform' or 'growth'") from None
    r = p - m @ p / m.sum()
    d_mass = _to_inertia(np.einsum("ci,cj->cij", r, r) + _second_moments(components))
    var = np.einsum("cij,c->ij", d_mass**2, (margin * m / divisor) ** 2)
    for k in range(3):
        e = np.eye(3)[k]
        ds = np.einsum("c,i,cj->cij", m, e, r)
        d_pos = _to_inertia(ds + np.swapaxes(ds, 1, 2))
        var += np.einsum("cij,c->ij", d_pos**2, (tol[:, k] / 3) ** 2)
    return np.sqrt(var)


def monte_carlo(components, n: int = 50_000, mode: str = "symmetric", seed: int | None = 1) -> np.ndarray:
    """Inertia tensors of n random spacecraft, shape (n, 3, 3) [kg m^2]."""
    m, p, margin, tol = _arrays(components)
    rng = np.random.default_rng(seed)
    if mode == "symmetric":
        masses = np.clip(rng.normal(m, margin * m / 3, size=(n, m.size)), 1e-9, None)
    else:
        masses = rng.uniform(*mass_bounds(components, mode), size=(n, m.size))
    pos = rng.normal(p, tol / 3, size=(n, *p.shape))
    total = masses.sum(1)
    cog = np.einsum("nc,nci->ni", masses, pos) / total[:, None]
    s = (np.einsum("nc,nci,ncj->nij", masses, pos, pos)
         + np.einsum("nc,cij->nij", masses, _second_moments(components))
         - np.einsum("n,ni,nj->nij", total, cog, cog))
    return _to_inertia(s)

"""Centre-of-gravity uncertainty of a spacecraft from component mass and position uncertainty.

Each component has a nominal mass m_i, a nominal CoG position p_i = (x, y, z),
a mass uncertainty (from its maturity margin) and a position tolerance.

Nominal CoG:
    P = sum(m_i p_i) / M,   M = sum(m_i)

Three ways to bound how far the CoG can move:

1. Worst case (every component at its least favourable extreme, per axis).
   Mass:     each mass goes to its max if the component sits beyond the CoG on that
             axis, to its min if it sits short of it (repeat until stable, because
             the CoG moves as the masses change).
   Position: every component shifted by its full tolerance in the same direction,
             adding sum(m_i * tol_i) / M.
   Very conservative: all extremes at once almost never happen.

2. Analytical 3-sigma (first-order / RSS propagation). Linearising P around the
   nominal values:
       dX/dm_i = (x_i - X) / M        dX/dx_i = m_i / M
       sigma_X^2 = sum( ((x_i - X)/M)^2 sigma_m_i^2 + (m_i/M)^2 sigma_x_i^2 )
   Report X +/- 3 sigma_X (about 99.73 % if the result is near-normal).

3. Monte Carlo. Draw N random satellites, compute each CoG, and read the spread
   and the probability of breaking the requirement directly. Needs no
   linearisation and handles any distribution, including skewed mass growth.

Mass uncertainty model (choose one):
- "symmetric": mass ~ Normal(m, sigma), with 3 sigma = margin x m. The margin is a
               +/- 3 sigma estimate of how wrong the mass may be.
- "uniform":   mass ~ Uniform(m (1 - margin), m (1 + margin)). Any value inside +/- margin
               is equally likely; the margin is a hard bound.
- "growth":    mass ~ Uniform(m, m (1 + margin)). Masses only grow, as they usually do
               in practice. This moves the mean CoG, not just the spread.
Position:      each axis ~ Normal(p, sigma), with 3 sigma = tolerance.

Note: the CoG of the full spacecraft uses the masses WITHOUT the system margin,
because the system margin has no position. Check its effect separately by
placing it as a lumped mass at a pessimistic location, if your project asks.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np

MATURITY_MARGIN = {"off-the-shelf": 0.05, "modified": 0.10, "new": 0.20}
AXES = "xyz"


@dataclass(frozen=True)
class Component:
    name: str
    mass: float  # nominal mass [kg]
    position: tuple  # nominal CoG (x, y, z) [m]
    margin: float  # mass uncertainty as a fraction (e.g. 0.10)
    pos_tol: float | tuple = 0.0  # position tolerance [m], one value or per axis
    subsystem: str = ""
    size: tuple = (0.0, 0.0, 0.0)  # uniform box (a, b, c) [m], used for inertia only; 0 = point mass
    own_inertia: tuple | None = None  # (Ixx, Iyy, Izz) about its own CoG from CAD [kg m^2]; replaces size

    def __post_init__(self):
        if self.mass <= 0:
            raise ValueError(f"{self.name}: mass must be positive")
        if not 0 <= self.margin < 1:
            raise ValueError(f"{self.name}: margin must be a fraction between 0 and 1")

    @property
    def own_second_moment(self) -> np.ndarray:
        """Diagonal second moments per unit mass about the part's own CoG [m^2]."""
        if self.own_inertia is None:
            return np.asarray(self.size, float) ** 2 / 12
        i = np.asarray(self.own_inertia, float)
        j = (i.sum() / 2 - i) / self.mass
        if (j < -1e-12).any():
            raise ValueError(f"{self.name}: impossible inertia (one term exceeds the sum of the other two)")
        return j

    @property
    def tol(self) -> np.ndarray:
        t = np.broadcast_to(np.asarray(self.pos_tol, float), (3,))
        if (t < 0).any():
            raise ValueError(f"{self.name}: tolerance must be >= 0")
        return t


def _arrays(components):
    if not components:
        raise ValueError("no components")
    m = np.array([c.mass for c in components])
    p = np.array([c.position for c in components], float)
    margin = np.array([c.margin for c in components])
    tol = np.array([c.tol for c in components])
    return m, p, margin, tol


def nominal_cog(components) -> np.ndarray:
    m, p, _, _ = _arrays(components)
    return m @ p / m.sum()


def mass_bounds(components, mode: str = "symmetric") -> tuple:
    """(min, max) mass of each component under the chosen model."""
    m, _, margin, _ = _arrays(components)
    if mode in ("symmetric", "uniform"):
        return m * (1 - margin), m * (1 + margin)
    if mode == "growth":
        return m, m * (1 + margin)
    raise ValueError("mode must be 'symmetric', 'uniform' or 'growth'")


def worst_case(components, mode: str = "symmetric") -> dict:
    """Most negative and most positive CoG per axis [m], all extremes combined."""
    m, p, _, tol = _arrays(components)
    lo, hi = mass_bounds(components, mode)
    out = {}
    for k, axis in enumerate(AXES):
        res = []
        for sign in (-1, +1):
            masses = m.copy()
            for _ in range(50):  # converges in a few passes
                cog = masses @ p[:, k] / masses.sum()
                new = np.where(sign * (p[:, k] - cog) > 0, hi, lo)
                if np.array_equal(new, masses):
                    break
                masses = new
            cog = masses @ p[:, k] / masses.sum()
            res.append(cog + sign * (masses @ tol[:, k]) / masses.sum())
        out[axis] = tuple(res)
    return out


def analytical_mean(components, mode: str = "symmetric") -> np.ndarray:
    """Expected CoG [m], approximated as the CoG of the expected masses.

    Equals the nominal CoG for the symmetric model. With mass growth every mass
    grows by margin/2 on average, which pulls the CoG towards the components
    with the largest absolute growth:
        E[X] ~ sum(E[m_i] x_i) / sum(E[m_i]),   E[m_i] = m_i (1 + margin_i / 2)
    """
    m, p, margin, _ = _arrays(components)
    if mode in ("symmetric", "uniform"):
        expected = m
    elif mode == "growth":
        expected = m * (1 + margin / 2)
    else:
        raise ValueError("mode must be 'symmetric', 'uniform' or 'growth'")
    return expected @ p / expected.sum()


def analytical_sigma(components, mode: str = "symmetric") -> np.ndarray:
    """First-order 1-sigma of the CoG per axis [m]."""
    m, p, margin, tol = _arrays(components)
    if mode == "symmetric":
        sigma_m = margin * m / 3
    elif mode == "uniform":
        sigma_m = margin * m / np.sqrt(3)  # std of a uniform distribution of half-width margin*m
    elif mode == "growth":
        sigma_m = margin * m / np.sqrt(12)  # std of a uniform distribution of width margin*m
    else:
        raise ValueError("mode must be 'symmetric', 'uniform' or 'growth'")
    big_m = m.sum()
    cog = m @ p / big_m
    sigma_x = tol / 3
    var = (((p - cog) / big_m) ** 2 * sigma_m[:, None] ** 2).sum(0) + (((m / big_m)[:, None]) ** 2 * sigma_x**2).sum(0)
    return np.sqrt(var)


def monte_carlo(components, n: int = 100_000, mode: str = "symmetric", seed: int | None = 1) -> np.ndarray:
    """CoG of n random satellites, shape (n, 3) [m]."""
    m, p, margin, tol = _arrays(components)
    rng = np.random.default_rng(seed)
    if mode == "symmetric":
        masses = rng.normal(m, margin * m / 3, size=(n, m.size))
        masses = np.clip(masses, 1e-9, None)  # a 3-sigma = 20 % model never reaches 0, but stay safe
    elif mode == "uniform":
        masses = rng.uniform(m * (1 - margin), m * (1 + margin), size=(n, m.size))
    elif mode == "growth":
        masses = rng.uniform(m, m * (1 + margin), size=(n, m.size))
    else:
        raise ValueError("mode must be 'symmetric', 'uniform' or 'growth'")
    pos = rng.normal(p, tol / 3, size=(n, *p.shape))
    return np.einsum("nc,nck->nk", masses, pos) / masses.sum(1, keepdims=True)


def probability_outside(samples: np.ndarray, centre: tuple, half_widths: tuple) -> float:
    """Fraction of Monte Carlo CoGs outside a box centre +/- half_widths [m]."""
    inside = np.all(np.abs(samples - np.asarray(centre)) <= np.asarray(half_widths), axis=1)
    return 1 - inside.mean()


def load_csv(path: str | Path) -> list:
    """Read components from a CSV (opens in Excel).

    Columns: name, subsystem, mass_kg, maturity, margin_pct, x_mm, y_mm, z_mm, pos_tol_mm
    - margin_pct overrides maturity when filled (e.g. 15 for a 15 % margin).
    - maturity is off-the-shelf / modified / new (5 / 10 / 20 %).
    Optional, for inertia: size_x_mm, size_y_mm, size_z_mm (uniform box), or
    ixx_kgmm2, iyy_kgmm2, izz_kgmm2 about the part's own CoG, read from CAD.
    - pos_tol_mm is the 3-sigma position tolerance, the same on all three axes.
    """
    comps = []
    with open(path, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            if not (row.get("name") or "").strip():
                continue
            pct = (row.get("margin_pct") or "").strip()
            margin = float(pct) / 100 if pct else MATURITY_MARGIN[row["maturity"].strip()]
            comps.append(Component(
                name=row["name"].strip(),
                subsystem=(row.get("subsystem") or "").strip(),
                mass=float(row["mass_kg"]),
                position=tuple(float(row[f"{a}_mm"]) / 1000 for a in AXES),
                margin=margin,
                pos_tol=float(row.get("pos_tol_mm") or 0) / 1000,
                size=tuple(float(row.get(f"size_{a}_mm") or 0) / 1000 for a in AXES),
                own_inertia=(tuple(float(row[f"i{a}{a}_kgmm2"]) * 1e-6 for a in AXES)
                             if (row.get("ixx_kgmm2") or "").strip() else None),
            ))
    return comps

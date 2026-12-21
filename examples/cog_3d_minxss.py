"""Worked example: 3D CoG uncertainty cloud of the MinXSS 3U CubeSat.

Data
----
Masses and volumes: MinXSS CubeSat Resource Breakdown, Table 1 of
  Mason et al., "Miniature X-Ray Solar Spectrometer (MinXSS) - A Science-Oriented,
  University 3U CubeSat", J. Spacecraft and Rockets 53(2), 2016 (arXiv:1508.05354).
Component positions: ASSUMED placeholders. The paper's text does not give them
  (only that +X faces the Sun and the radiator is on -Y), so the CoG values are
  illustrative, not the real spacecraft's.
Margins: hypothetical, as if the spacecraft were at PDR: 5 % for flown COTS units,
  10 % for CU boards with heritage, 20 % for new designs.
Envelope and CoG limits: CubeSat Design Specification Rev 14.1, 3U:
  100 x 100 x 340.5 mm, CoG within +/-20 mm in X and Y and +/-70 mm in Z of the
  geometric centre.

Method: component CoGs stay fixed (uniform parts), only the masses vary.

Outputs: docs/minxss_cog_3d.png (static) and docs/minxss_cog_3d.html (interactive,
rotate and zoom in a browser).

Run from the repository root:
    python -m examples.cog_3d_minxss
    python -m examples.cog_3d_minxss --mode uniform
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from aerotools import cog_uncertainty as cu

HERE = Path(__file__).resolve().parent
CSV = HERE / "data" / "minxss_3u.csv"
DOCS = HERE.parent / "docs"
ENVELOPE = np.array([100.0, 100.0, 340.5])  # mm, CDS 3U
CG_LIMIT = np.array([20.0, 20.0, 70.0])  # mm, CDS 3U
PLOTLY_CDN = "https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js"


def load():
    comps = cu.load_csv(CSV)
    with open(CSV, newline="", encoding="utf-8-sig") as f:
        volumes = [float(r["volume_cm3"]) for r in csv.DictReader(f)]
    return comps, np.array(volumes)


def stats(comps, mode, n):
    cog = cu.nominal_cog(comps) * 1e3
    mc = cu.monte_carlo(comps, n, mode, seed=7) * 1e3  # mm
    mean, cov = mc.mean(0), np.cov(mc.T)
    d = np.sqrt(np.einsum("ni,ij,nj->n", mc - mean, np.linalg.inv(cov), mc - mean))  # sigma level
    return cog, mc, mean, cov, d


def report(comps, mode, cog, mc, mean, cov, d):
    sig = np.sqrt(np.diag(cov))
    wc = cu.worst_case(comps, mode)
    a_mean = cu.analytical_mean(comps, mode) * 1e3
    a_sig = cu.analytical_sigma(comps, mode) * 1e3
    total = sum(c.mass for c in comps)
    print(f"MinXSS 3U: {len(comps)} subsystems, {total*1e3:.1f} g (paper Table 1), mass model: {mode}\n")
    print(f"{'Component':<34}{'Mass (g)':>9}{'Margin':>8}{'x':>6}{'y':>6}{'z':>6}  (mm)")
    for c in comps:
        x, y, z = (v * 1e3 for v in c.position)
        print(f"{c.name:<34}{c.mass*1e3:>9.1f}{c.margin:>8.0%}{x:>6.0f}{y:>6.0f}{z:>6.0f}")
    print(f"\n{'Axis':<5}{'Nominal':>9}{'Analytical mean ±3σ':>22}{'MC mean':>9}{'MC ±3σ':>8}"
          f"{'MC 99.73 % range':>22}{'Worst case range':>22}{'CDS limit':>11}")
    for k, a in enumerate("xyz"):
        lo, hi = np.percentile(mc[:, k], [0.135, 99.865])
        print(f"{a.upper():<5}{cog[k]:>+9.2f}{a_mean[k]:>+14.2f} ±{3*a_sig[k]:>5.2f}{mean[k]:>+9.2f}{3*sig[k]:>8.2f}"
              f"{lo:>+11.2f} to {hi:>+6.2f}"
              f"{wc[a][0]*1e3:>+11.2f} to {wc[a][1]*1e3:>+6.2f}{CG_LIMIT[k]:>9.0f}")
    out = cu.probability_outside(mc / 1e3, (0, 0, 0), CG_LIMIT / 1e3)
    print(f"\nInside the 3σ ellipsoid: {np.mean(d <= 3):.1%} of samples "
          f"(theory for 3D normal: {chi2.cdf(9, 3):.1%})")
    print(f"Probability of breaking the CDS CoG limits: {out:.3%}")
    print(f"Margin to the Z limit from the worst 99.9 % CoG: "
          f"{CG_LIMIT[2] - np.abs(np.percentile(mc[:, 2], [0.05, 99.95])).max():.1f} mm")


def ellipsoid(mean, cov, k=3.0, n=30):
    vals, vecs = np.linalg.eigh(cov)
    u, v = np.meshgrid(np.linspace(0, 2 * np.pi, n), np.linspace(0, np.pi, n))
    sphere = np.stack([np.cos(u) * np.sin(v), np.sin(u) * np.sin(v), np.cos(v)], -1)
    pts = sphere @ (vecs * (k * np.sqrt(vals))).T + mean
    return pts[..., 0], pts[..., 1], pts[..., 2]


def box_edges(centre, size):
    c, h = np.asarray(centre), np.asarray(size) / 2
    corners = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]) * h + c
    edges = [(a, b) for a in range(8) for b in range(a + 1, 8) if np.sum(np.abs(corners[a] - corners[b]) > 1e-9) == 1]
    return [(corners[a], corners[b]) for a, b in edges]


def png(comps, volumes, cog, mc, mean, cov, d, mode):
    import matplotlib.pyplot as plt

    sub = slice(None, None, max(1, len(mc) // 6000))
    fig = plt.figure(figsize=(13, 7))

    ax = fig.add_subplot(1, 2, 1, projection="3d")
    for a, b in box_edges((0, 0, 0), ENVELOPE):
        ax.plot(*zip(a, b), color="0.35", lw=1)
    for a, b in box_edges((0, 0, 0), 2 * CG_LIMIT):
        ax.plot(*zip(a, b), color="#c0392b", lw=0.8, ls="--")
    pos = np.array([c.position for c in comps]) * 1e3
    masses = np.array([c.mass for c in comps])
    ax.scatter(*pos.T, s=masses / masses.max() * 400, color="#f0a500", alpha=0.6, edgecolor="k", lw=0.5)
    for c, p in zip(comps, pos):
        ax.text(*p, " " + c.name.split(" ")[1] if c.name.startswith(("CU", "BCT", "AstroDev", "Amptek")) else c.name,
                fontsize=6.5)
    ax.scatter(*mc[sub].T, s=1, color="#1f5fa8", alpha=0.3)
    ax.set(xlabel="X [mm]", ylabel="Y [mm]", zlabel="Z [mm]", title="MinXSS 3U: components and CoG cloud")
    ax.set_box_aspect(ENVELOPE)

    ax = fig.add_subplot(1, 2, 2, projection="3d")
    pts, dd = mc[sub], d[sub]
    order = np.argsort(-dd)  # outer (rare) points first, so the dense core stays visible on top
    sc = ax.scatter(*pts[order].T, c=dd[order], cmap="viridis_r", s=3, vmin=0, vmax=4, alpha=0.8)
    ax.plot_wireframe(*ellipsoid(mean, cov, n=24), color="#c0392b", lw=0.4, alpha=0.6)
    ax.scatter(*cog, color="#c0392b", s=40, label="Nominal CoG")
    ax.set(xlabel="X [mm]", ylabel="Y [mm]", zlabel="Z [mm]", title="Zoom: CoG cloud with 3σ ellipsoid")
    half = np.abs(mc[sub] - mean).max(0).max() * 1.05  # same scale on all axes: true shape of the cloud
    ax.set(xlim=(mean[0] - half, mean[0] + half), ylim=(mean[1] - half, mean[1] + half),
           zlim=(mean[2] - half, mean[2] + half))
    ax.set_box_aspect((1, 1, 1))
    ax.locator_params(nbins=5)
    fig.colorbar(sc, ax=ax, shrink=0.6, label="Distance from mean [σ]")
    fig.suptitle(f"CoG uncertainty from mass margins, {len(mc):,} Monte Carlo samples ({mode} mass model)")
    fig.subplots_adjust(left=0.02, right=0.95, bottom=0.04, top=0.9, wspace=0.05)
    fig.savefig(DOCS / "minxss_cog_3d.png", dpi=150)


def html(comps, volumes, cog, mc, mean, cov, d, mode):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    sub = slice(None, None, max(1, len(mc) // 6000))
    fig = make_subplots(rows=1, cols=2, specs=[[{"type": "scene"}, {"type": "scene"}]],
                        subplot_titles=("Satellite: components and CoG cloud",
                                        "Zoom: CoG cloud coloured by σ, 3σ ellipsoid"))

    def lines(edges, color, name, dash="solid"):
        xs, ys, zs = [], [], []
        for a, b in edges:
            xs += [a[0], b[0], None]; ys += [a[1], b[1], None]; zs += [a[2], b[2], None]
        return go.Scatter3d(x=xs, y=ys, z=zs, mode="lines", name=name,
                            line=dict(color=color, width=3, dash=dash), hoverinfo="skip")

    fig.add_trace(lines(box_edges((0, 0, 0), ENVELOPE), "#555", "3U envelope"), 1, 1)
    fig.add_trace(lines(box_edges((0, 0, 0), 2 * CG_LIMIT), "#c0392b", "CDS CoG limit box", "dash"), 1, 1)
    palette = ["#f0a500", "#2a9d8f", "#e76f51", "#8e7dbe", "#e9c46a", "#264653", "#f4a261", "#9c9c9c"]
    for c, vol, col in zip(comps, volumes, palette):
        side = vol ** (1 / 3) * 10  # cm3 -> equivalent cube side in mm
        p = np.array(c.position) * 1e3
        corners = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]) * side / 2 + p
        fig.add_trace(go.Mesh3d(
            x=corners[:, 0], y=corners[:, 1], z=corners[:, 2], alphahull=0, opacity=0.35, color=col,
            name=f"{c.name} ({c.mass*1e3:.0f} g ±{c.margin:.0%})", showlegend=True,
            hovertemplate=f"{c.name}<br>{c.mass*1e3:.1f} g ±{c.margin:.0%}<br>"
                          f"CoG ({p[0]:.0f}, {p[1]:.0f}, {p[2]:.0f}) mm<extra></extra>"), 1, 1)
    fig.add_trace(go.Scatter3d(x=mc[sub, 0], y=mc[sub, 1], z=mc[sub, 2], mode="markers",
                               marker=dict(size=1.5, color="#1f5fa8"), name="Monte Carlo CoG",
                               hoverinfo="skip"), 1, 1)

    fig.add_trace(go.Scatter3d(
        x=mc[sub, 0], y=mc[sub, 1], z=mc[sub, 2], mode="markers", showlegend=False,
        marker=dict(size=2, color=d[sub], colorscale="Viridis", reversescale=True, cmin=0, cmax=4,
                    colorbar=dict(title="σ from mean", x=1.0, len=0.6)),
        hovertemplate="(%{x:.2f}, %{y:.2f}, %{z:.2f}) mm<extra></extra>"), 1, 2)
    ex, ey, ez = ellipsoid(mean, cov)
    fig.add_trace(go.Surface(x=ex, y=ey, z=ez, opacity=0.15, showscale=False, name="3σ ellipsoid",
                             colorscale=[[0, "#c0392b"], [1, "#c0392b"]], hoverinfo="skip"), 1, 2)
    fig.add_trace(go.Scatter3d(x=[cog[0]], y=[cog[1]], z=[cog[2]], mode="markers", name="Nominal CoG",
                               marker=dict(size=6, color="#c0392b")), 1, 2)

    axis = dict(xaxis_title="X [mm]", yaxis_title="Y [mm]", zaxis_title="Z [mm]")
    fig.update_layout(
        title=dict(text=f"MinXSS 3U CubeSat: CoG uncertainty from mass margins "
                        f"({len(mc):,} Monte Carlo samples, {mode} model)<br><sup>Masses from the MinXSS paper; component positions and margins are assumed</sup>", x=0.5),
        scene=dict(aspectmode="data", camera=dict(eye=dict(x=1.8, y=1.4, z=0.6)), **axis),
        scene2=dict(aspectmode="cube", **axis),
        legend=dict(orientation="h", y=-0.05, font=dict(size=10)),
        margin=dict(l=0, r=0, t=90, b=0), height=760, template="plotly_white")
    text = fig.to_html(full_html=True, include_plotlyjs=False)
    text = text.replace("<head>", f'<head><meta name="viewport" content="width=device-width, initial-scale=1">'
                                  f'<title>MinXSS CoG uncertainty</title><script src="{PLOTLY_CDN}"></script>', 1)
    (DOCS / "minxss_cog_3d.html").write_text(text, encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["symmetric", "uniform", "growth"], default="symmetric")
    ap.add_argument("--n", type=int, default=100_000)
    args = ap.parse_args()
    comps, volumes = load()
    res = stats(comps, args.mode, args.n)
    report(comps, args.mode, *res)
    png(comps, volumes, *res, args.mode)
    html(comps, volumes, *res, args.mode)
    print("\nSaved docs/minxss_cog_3d.png and docs/minxss_cog_3d.html")


if __name__ == "__main__":
    main()

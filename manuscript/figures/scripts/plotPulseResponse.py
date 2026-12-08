#!/usr/bin/env python3
"""Figure of the response to one pulse: deformation against time and views of the drop.

Usage (from the repository root):
  .venv/bin/python manuscript/figures/scripts/plotPulseResponse.py

Writes manuscript/figures/pulseResponse.pdf from the runs pulseA and pulseB of
studies/05-forcedChecks:
  (a), (b)  deformation against time (D.csv), with the time the field is on shaded and a circle
            at the time of each view
  (c), (d)  views of the drop at six times, seen from the side. The outline of each view is the
            meridian outline of the drop. It is read from the images that ParaView rendered on
            smartsimet (studies/tools/renderDrop.py, stored in manuscript/figures/snapshots),
            where the alpha channel marks the drop. The surface of revolution of this outline
            is shaded here as a drop of water lit from the upper left. All views have the same
            scale. The views taken while the field is on have the same grey background as the
            shaded interval of (a) and (b), and the two groups are labelled "field on" and
            "field off".
Both runs: Ca_E = 0.4, lambda = 0.1, 40 cells per radius. The field points to the right.
"""
import csv
import os

import numpy as np
from scipy.interpolate import UnivariateSpline

from figstyle import BLACK, BLUE, OUT, ROOT, plt, save, style

RUNS = os.path.join(ROOT, "studies", "05-forcedChecks", "runs")
SNAP = os.path.join(OUT, "snapshots")
TIC = 0.0316227766016838
GREY = "0.90"
# run, pulse length, title of the curve, title of the views, times of the views (t_ic)
CASES = (("pulseA", 1.25, r"(a)  $\mathit{Oh} = 0.1$,  $t_p = 1.25\,t_{ic}$", r"(c)  $\mathit{Oh} = 0.1$",
          (0.05, 0.60, 1.25, 1.80, 2.50, 3.20)),
         ("pulseB", 3.0, r"(b)  $\mathit{Oh} = 1$,  $t_p = 3\,t_{ic}$", r"(d)  $\mathit{Oh} = 1$",
          (0.05, 1.00, 2.00, 3.00, 4.25, 5.50)))
VIEW = (2.25, 1.35)          # half-width and half-height of a stored image, in radii
SHOWN = (1.95, 1.10)         # part of the view that is shown
PPR, SS = 220, 2             # pixels per radius of a shaded view, and samples per pixel side
DEEP, PALE = np.array([0.08, 0.30, 0.64]), np.array([0.80, 0.94, 1.00])     # colours of the drop
LIGHT = np.array([-0.45, 0.60, 0.66]) / np.linalg.norm([-0.45, 0.60, 0.66])  # towards the light


def load(run):
    rows = list(csv.DictReader(open(os.path.join(RUNS, run, "D.csv"))))
    return (np.array([float(r["t"]) for r in rows]) / TIC,
            np.array([float(r["D"]) for r in rows]))


def outline(run, t):
    """Radius of the drop along the axis, from the alpha channel of a stored image.

    Returns a spline of r(x)^2 and the positions of the two ends, in radii. The square of the
    radius is used because it goes to zero linearly at the ends of the drop.
    """
    alpha = plt.imread(os.path.join(SNAP, "%s_%.2f.png" % (run, t)))[..., 3]
    px = 2 * VIEW[0] / alpha.shape[1]
    x = (np.arange(alpha.shape[1]) + 0.5) * px - VIEW[0]
    r = alpha.sum(axis=0) * px / 2                   # half of the covered height of each column
    cols = np.where(r > 0)[0]
    lo, hi = x[cols[0]] - px / 2, x[cols[-1]] + px / 2
    xs = np.concatenate(([lo], x[cols], [hi]))
    r2 = np.concatenate(([0.0], r[cols] ** 2, [0.0]))
    # smoothing spline: r is known to half a pixel, which is about 0.004 in r^2
    weight = np.full(xs.size, 1 / 0.004)
    weight[[0, -1]] *= 100
    return UnivariateSpline(xs, r2, w=weight, k=3, s=xs.size), lo, hi


def view(run, t):
    """Shaded side view of the surface of revolution of the outline, as an RGBA image."""
    spline, lo, hi = outline(run, t)
    nx, ny = int(2 * SHOWN[0] * PPR) * SS, int(2 * SHOWN[1] * PPR) * SS
    gx = (np.arange(nx) + 0.5) / nx * 2 * SHOWN[0] - SHOWN[0]
    gy = SHOWN[1] - (np.arange(ny) + 0.5) / ny * 2 * SHOWN[1]
    g = np.clip(gx, lo, hi)
    r2 = np.where((gx > lo) & (gx < hi), np.clip(spline(g), 0, None), 0.0)
    m = 0.5 * spline.derivative()(g)                 # r dr/dx
    r2, m, y = np.broadcast_arrays(r2[None, :], m[None, :], gy[:, None])
    inside = (y ** 2 < r2).astype(float)
    z = np.sqrt(np.clip(r2 - y ** 2, 0, None))
    # unit normal of the surface y^2 + z^2 = r(x)^2 on the side that faces the viewer
    normal = np.stack((-m, y, z), axis=-1) / (np.sqrt(m ** 2 + r2) + 1e-12)[..., None]
    # pale on the side away from the light, darker towards the outline, with a highlight
    side = LIGHT[:2] / np.hypot(LIGHT[0], LIGHT[1])
    away = np.clip(0.5 - 0.5 * (normal[..., :2] @ side), 0, 1)
    colour = DEEP + (PALE - DEEP) * (away ** 1.9)[..., None]
    colour *= (0.62 + 0.38 * np.clip(normal[..., 2], 0, 1) ** 0.6)[..., None]
    half = (LIGHT + [0.0, 0.0, 1.0]) / np.linalg.norm(LIGHT + [0.0, 0.0, 1.0])
    gloss = np.clip(normal @ half, 0, 1)
    colour = np.clip(colour + (gloss ** 220 + 0.20 * gloss ** 18)[..., None], 0, 1)
    # average the samples of each pixel, with the colour weighted by the coverage
    image = np.dstack((colour * inside[..., None], inside))
    image = image.reshape(ny // SS, SS, nx // SS, SS, 4).mean(axis=(1, 3))
    cover = image[..., 3:]
    image[..., :3] = np.where(cover > 0, image[..., :3] / np.maximum(cover, 1e-9), 0)
    return image


def main():
    fig = plt.figure(figsize=(11.5, 9.5))
    outer = fig.add_gridspec(3, 1, height_ratios=[1.0, 0.30, 0.30], hspace=0.64)
    top = outer[0].subgridspec(1, 2, wspace=0.26)
    for j, (run, tp, title, title_views, times) in enumerate(CASES):
        ax = fig.add_subplot(top[0, j])
        t, D = load(run)
        ax.axvspan(0.0, tp, color=GREY, lw=0, zorder=0)
        ax.plot(t, D, color=BLUE, lw=2.2)
        ax.plot(times, np.interp(times, t, D), ls="none", marker="o", ms=7, mfc="white",
                mec=BLACK, mew=1.4, zorder=3, clip_on=False)
        ax.set_xlim(0, t[-1])
        ax.set_ylim(0, 0.5)
        ax.set_xlabel(r"Time $t/t_{ic}$")
        ax.set_ylabel(r"Deformation $D$")
        ax.set_title(title, loc="left", pad=8)
        ax.text(0.5 * tp, 0.455, "field on", ha="center", va="center", fontsize=16)
        style(ax, grid=False)

        strip = outer[1 + j].subgridspec(1, len(times), wspace=0.04)
        for k, tk in enumerate(times):
            ax = fig.add_subplot(strip[0, k])
            ax.set_facecolor(GREY if tk <= tp else "white")
            ax.imshow(view(run, tk), extent=(-SHOWN[0], SHOWN[0], -SHOWN[1], SHOWN[1]),
                      interpolation="lanczos")
            ax.set_xlim(-SHOWN[0], SHOWN[0])
            ax.set_ylim(-SHOWN[1], SHOWN[1])
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)
            ax.set_xlabel(r"$%g\,t_{ic}$" % tk, fontsize=16, labelpad=5)
            if k == 0:
                ax.set_title(title_views + r",   field on,  $E \longrightarrow$", loc="left", pad=8)
            elif tk > tp and times[k - 1] <= tp:
                ax.set_title("field off", loc="left", pad=8)
    save(fig, "pulseResponse.pdf")
    return fig


if __name__ == "__main__":
    main()

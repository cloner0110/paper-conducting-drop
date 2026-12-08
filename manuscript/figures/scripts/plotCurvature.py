#!/usr/bin/env python3
"""Figure of the surface-tension verification: a drop with no electric field.

Usage (from the repository root):
  .venv/bin/python manuscript/figures/scripts/plotCurvature.py

Writes manuscript/figures/curvatureCheck.pdf from the D.csv files of
studies/00-hydroChecks (stock interFoam curvature) and studies/04-levelSetCurvature
(level-set curvature):
  (a) relaxation of a slightly prolate drop at 40 cells per radius against the creeping-flow
      result D0 exp(-t/tau), tau = 0.21875 in the units of the case (lambda = 1)
  (b) deformation of a drop that starts as a sphere
"""
import csv
import os

import numpy as np

from figstyle import (BLACK, BLUE, DASH_DOT, DASH_DOTTED, DASH_LONG, GRAY, MAGENTA, RED, ROOT,
                      plt, save, style)

OF = os.path.join(ROOT, "studies")
TAU = 0.21875


def load(study, run, name="D.csv"):
    rows = list(csv.DictReader(open(os.path.join(OF, study, "runs", run, name))))
    return np.array([float(r["t"]) for r in rows]), np.array([float(r["D"]) for r in rows])


def main():
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2))
    ax = axes[0]
    xx = np.linspace(0, 1.9, 100)
    ax.plot(xx, np.exp(-xx), color=BLACK, lw=1.6, label=r"theory, $\exp(-t/\tau)$")
    # Colours mean the same in both panels: red is the curvature of interFoam, blue the level
    # set with 40 steps, magenta the level set with 15 steps.
    for study, run, name, col, dash, lab in (
            ("00-hydroChecks", "relax_s0_c0.5", "D.csv", RED, DASH_DOT, "interFoam"),
            ("04-levelSetCurvature", "relax_cpr40_rerun", "D.csv", MAGENTA, DASH_DOTTED,
             r"level set, $N = 15$"),
            ("04-levelSetCurvature", "relax_cpr40_n40_rerun", "D.csv", BLUE, DASH_LONG,
             r"level set, $N = 40$")):
        t, D = load(study, run, name)
        ax.plot(t / TAU, D / D[0], color=col, lw=2.0, dashes=dash, label=lab)
    ax.set_xlim(0, 1.9)
    ax.set_ylim(0, 1.05)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_xlabel(r"Time $t/\tau$")
    ax.set_ylabel(r"Deformation $D/D_0$")
    ax.set_title("(a)  released from a prolate shape", loc="left", pad=8)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.15), ncol=2, fontsize=15,
              handlelength=2.2, columnspacing=1.0, borderaxespad=0.2)
    style(ax)
    ax = axes[1]
    for study, run, name, col, dash, lab in (
            ("00-hydroChecks", "static_s0", "D.csv", RED, DASH_DOT, "interFoam, 40 cells"),
            ("04-levelSetCurvature", "static_cpr20_n40", "D.csv", BLUE, DASH_DOTTED,
             "level set, 20 cells"),
            ("04-levelSetCurvature", "static_cpr40_n40", "D_partial.csv", BLUE, DASH_LONG,
             "level set, 40 cells")):
        t, D = load(study, run, name)
        ax.plot(t / TAU, 1e3 * D, color=col, lw=2.0, dashes=dash, label=lab)
    ax.axhline(0.0, color=GRAY, lw=0.8)
    ax.set_xlim(0, 0.95)
    ax.set_ylim(-1.5, 3.0)
    ax.set_xlabel(r"Time $t/\tau$")
    ax.set_ylabel(r"Deformation $D \times 10^{3}$")
    ax.set_title("(b)  starting as a sphere", loc="left", pad=8)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.15), ncol=2, fontsize=15,
              handlelength=2.2, columnspacing=1.0, borderaxespad=0.2)
    style(ax)
    fig.tight_layout(w_pad=3.0)
    save(fig, "curvatureCheck.pdf")


if __name__ == "__main__":
    main()

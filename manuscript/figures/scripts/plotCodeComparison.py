#!/usr/bin/env python3
"""Figure of the comparison with Basilisk: deformation against time for the two pulses.

Usage (from the repository root):
  .venv/bin/python manuscript/figures/scripts/plotCodeComparison.py

Writes manuscript/figures/codeComparison.pdf and prints the numbers quoted in the paper.
  line     interDielectricFoam, runs pulseA and pulseB of studies/05-forcedChecks (D.csv,
           every 0.05 t_ic, 40 cells per radius)
  squares  Basilisk, studies/08-basiliskCheck (D.csv, measured on the interfaces that the run
           stored every 0.5 t_ic, 51 cells per radius)
Both codes measure L on the axis and B on the plane x = 0. Both runs: Ca_E = 0.4, lambda = 0.1.
"""
import csv
import os

import numpy as np

from figstyle import BLUE, RED, ROOT, plt, save, style

OF = os.path.join(ROOT, "studies", "05-forcedChecks", "runs")
BAS = os.path.join(ROOT, "studies", "08-basiliskCheck", "runs")
TIC = 0.0316227766016838     # inertio-capillary time in the units of the OpenFOAM case
A = 0.1                      # drop radius in the units of the OpenFOAM case
GREY = "0.90"
CASES = (("pulseA", 1.25, r"(a)  $\mathit{Oh} = 0.1$,  $t_p = 1.25\,t_{ic}$"),
         ("pulseB", 3.0, r"(b)  $\mathit{Oh} = 1$,  $t_p = 3\,t_{ic}$"))


def table(path, *names):
    rows = list(csv.DictReader(open(path)))
    return [np.array([float(r[n]) for r in rows]) for n in names]


def main():
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.9), gridspec_kw={"wspace": 0.26})
    for ax, (run, tp, title) in zip(axes, CASES):
        t, L, D = table(os.path.join(OF, run, "D.csv"), "t", "L", "D")
        t, L = t / TIC, L / A
        tb, Lb, Db, Bb, Bmax = table(os.path.join(BAS, run, "D.csv"), "t", "L", "D", "B", "Bmax")
        keep = (tb > 0) & (tb <= t[-1] + 1e-3)
        tb, Lb, Db, Bb, Bmax = tb[keep], Lb[keep], Db[keep], Bb[keep], Bmax[keep]
        ax.axvspan(0.0, tp, color=GREY, lw=0, zorder=0)
        h1, = ax.plot(t, D, color=BLUE, lw=2.2, label="interDielectricFoam")
        h2, = ax.plot(tb, Db, ls="none", marker="s", ms=8, mfc="white", mec=RED, mew=1.8, zorder=3,
                      label="Basilisk", clip_on=False)
        ax.text(0.5 * tp, 0.455, "field on", ha="center", va="center", fontsize=16)
        ax.set_xlim(0, t[-1])
        ax.set_ylim(0, 0.5)
        ax.set_xlabel(r"Time $t/t_{ic}$")
        ax.set_ylabel(r"Deformation $D$")
        ax.set_title(title, loc="left", pad=8)
        style(ax)

        # Numbers quoted in the paper.
        print("%s  (peak of interDielectricFoam %.4f at %.2f t_ic)" % (run, D.max(), t[D.argmax()]))
        print("   t/t_ic   D here  D Basilisk    diff  diff/peak   L here  L Basilisk  waist")
        for x, lb, db, bb, bm in zip(tb, Lb, Db, Bb, Bmax):
            d, l = np.interp(x, t, D), np.interp(x, t, L)
            print("   %5.2f   %.4f     %.4f   %+.4f   %5.1f%%   %.3f     %.3f     %s"
                  % (x, d, db, db - d, 100 * (db - d) / D.max(), l, lb,
                     "yes" if bm - bb > 1e-3 else "no"))
        diff = Db - np.interp(tb, t, D)
        print("   largest difference %.4f at %.1f t_ic" % (np.abs(diff).max(), tb[np.abs(diff).argmax()]))
        # The log of Basilisk has D every 0.05 t_ic with B as the largest radius. It is the same
        # measure only when no stored interface has a waist.
        tl, Dl = table(os.path.join(BAS, run, "Dlog.csv"), "t", "D")
        waist = (Bmax - Bb > 1e-3).any()
        print("   Basilisk log (B = largest radius): peak %.4f at %.2f t_ic, %.4f above the peak here, %s"
              % (Dl.max(), tl[Dl.argmax()], Dl.max() - D.max(),
                 "a lower bound, the drop has a waist" if waist else "same measure, no waist"))
    fig.legend(handles=[h1, h2], frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.97),
               ncol=2, handlelength=2.2, columnspacing=2.5)
    save(fig, "codeComparison.pdf")


if __name__ == "__main__":
    main()

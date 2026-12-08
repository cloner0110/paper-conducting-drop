#!/usr/bin/env python3
"""Figure of the peak deformation of the runs against the product of pulse strength and length.

Usage (from the repository root):
  .venv/bin/python manuscript/figures/scripts/plotImpulse.py

Reads studies/07-pulseMap/results.csv and uses the runs themselves, not the regression model:
all runs with a known peak (fit and test runs) whose peak comes after the end of the pulse.
  (a) peak deformation against Ca_E t_p/t_ic, in four bands of the Ohnesorge number, with the
      line of the mean ratio of the band with the smallest Ohnesorge numbers
  (b) the ratio of the peak deformation to Ca_E t_p/t_ic against the Ohnesorge number
Writes manuscript/figures/impulseScaling.pdf and prints the numbers quoted in the paper.
"""
import csv
import os

import numpy as np
from matplotlib.ticker import FuncFormatter, NullFormatter

from figstyle import BLACK, BLUE, MAGENTA, RED, ROOT, plt, save, style

RESULTS = os.path.join(ROOT, "studies", "07-pulseMap", "results.csv")
BANDS = ((0.0, 0.2, BLUE, "o", r"$\mathit{Oh} < 0.2$"), (0.2, 0.6, RED, "s", r"$0.2$ to $0.6$"),
         (0.6, 1.5, BLACK, "^", r"$0.6$ to $1.5$"), (1.5, 9.9, MAGENTA, "D", r"$\mathit{Oh} > 1.5$"))
PLAIN = FuncFormatter(lambda v, _: "%g" % v)


def load():
    rows = [r for r in csv.DictReader(open(RESULTS)) if r["inRange"] == "1" and r.get("shed", "0") != "1"]
    f = lambda k: np.array([float(r[k]) for r in rows])
    after = f("tmaxIc") > f("tpIc")                  # peak after the end of the pulse
    return f("CaE")[after], f("Oh")[after], f("tpIc")[after], f("Dmax")[after]


def main():
    ca, oh, tp, D = load()
    x = ca * tp
    ratio = D / x
    low = oh < BANDS[0][1]
    mean = float(ratio[low].mean())
    print("%d runs with the peak after the pulse" % len(D))
    for lo, hi, _, _, label in BANDS:
        k = (oh >= lo) & (oh < hi)
        print("  Oh %.1f to %.1f: %d runs, D_max/(Ca_E t_p/t_ic) from %.2f to %.2f, mean %.2f"
              % (lo, hi, k.sum(), ratio[k].min(), ratio[k].max(), ratio[k].mean()))
    print("  Oh < %.1f: product from %.3f to %.2f, Ca_E from %.2f to %.2f, t_p from %.2f to %.2f"
          % (BANDS[0][1], x[low].min(), x[low].max(), ca[low].min(), ca[low].max(), tp[low].min(), tp[low].max()))
    print("  Oh < %.1f: mean ratio %.2f, so the product is %.2f times the peak deformation"
          % (BANDS[0][1], mean, 1.0 / mean))
    short = low & (tp < 1.5)
    print("  Oh < %.1f and t_p < 1.5: %d runs, ratio from %.2f to %.2f, mean %.2f"
          % (BANDS[0][1], short.sum(), ratio[short].min(), ratio[short].max(), ratio[short].mean()))

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2), gridspec_kw={"wspace": 0.30})
    ax = axes[0]
    xx = np.array([0.01, 1.0])
    xx = np.array([0.008, 1.0])
    fit, = ax.loglog(xx, mean * xx, color=BLACK, lw=1.2)
    handles = []
    for lo, hi, col, marker, label in BANDS:
        k = (oh >= lo) & (oh < hi)
        h, = ax.loglog(x[k], D[k], ls="none", marker=marker, ms=7, mfc="none", mec=col, mew=1.6,
                       label=label)
        handles.append(h)
        axes[1].semilogx(oh[k], ratio[k], ls="none", marker=marker, ms=7, mfc="none", mec=col, mew=1.6)
    ax.set_xlim(0.008, 5)
    ax.set_ylim(0.002, 0.6)
    ax.legend([fit], [r"$D_{\max} = %.2f\,Ca_E\,t_p/t_{ic}$" % mean], frameon=False, loc="lower right",
              handlelength=1.4, handletextpad=0.5, borderaxespad=0.3)
    ax.set_xlabel(r"$Ca_E\,t_p/t_{ic}$")
    ax.set_ylabel(r"Peak deformation $D_{\max}$")
    ax.set_title("(a)", loc="left", pad=8)
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_formatter(PLAIN)
        a.set_minor_formatter(NullFormatter())
    style(ax, minor_x=False, minor_y=False)

    ax = axes[1]
    ax.plot([0.04, BANDS[0][1]], [mean, mean], color=BLACK, lw=1.2)
    ax.text(1.12 * BANDS[0][1], mean, "mean %.2f" % mean, ha="left", va="center", fontsize=16)
    ax.set_xlim(0.04, 4)
    ax.set_ylim(0, 1.2)
    ax.set_xlabel(r"Ohnesorge number $\mathit{Oh}$")
    ax.set_ylabel(r"$D_{\max}\,/\,(Ca_E\,t_p/t_{ic})$")
    ax.set_title("(b)", loc="left", pad=8)
    ax.xaxis.set_major_formatter(PLAIN)
    ax.xaxis.set_minor_formatter(NullFormatter())
    style(ax, minor_x=False)
    fig.legend(handles=handles, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.97), ncol=4,
               handletextpad=0.2, columnspacing=1.6)
    save(fig, "impulseScaling.pdf")


if __name__ == "__main__":
    main()

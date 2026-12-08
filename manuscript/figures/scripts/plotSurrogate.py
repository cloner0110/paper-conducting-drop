#!/usr/bin/env python3
"""Figures of the regression model of the peak deformation.

Usage (from the repository root, after studies/07-pulseMap/surrogate.py):
  .venv/bin/python manuscript/figures/scripts/plotSurrogate.py

Reads studies/07-pulseMap/results.csv, leaveOneOut.csv, testPredictions.csv and model.json, fits
the same Gaussian process as surrogate.py and writes three figures:
  surrogateTest.pdf     (a) model against runs, for the runs of the fit (each predicted by a
                        model fitted without it) and for the test runs; (b) error on the test
                        runs against the number of runs used for the fit
  peakAgainstPulse.pdf  peak deformation against the pulse length for four pulse strengths,
                        for an inertial and a viscous case, with a band of one standard
                        deviation of the model (about twice its rms error on the test runs)
  safePulses.pdf        lines of equal peak deformation in the plane of pulse length and
                        pulse strength, for the same two cases

In the last two figures the model is replaced by its running maximum over shorter pulses of the
same strength, because a longer pulse cannot give a smaller peak (the drop goes through the
same states up to the end of the shorter pulse, and the field only elongates it further). The
script prints the largest change this makes.
"""
import csv
import json
import os
import sys
import warnings

import numpy as np
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, NullFormatter

from figstyle import (BLACK, BLUE, DASH_DOT, DASH_DOTTED, DASH_LONG, MAGENTA, RED, ROOT, plt,
                      save, style)

STUDY = os.path.join(ROOT, "studies", "07-pulseMap")
sys.path.insert(0, STUDY)
import surrogate as sg  # noqa: E402

warnings.filterwarnings("ignore")

LAM = 0.1                                   # viscosity ratio of the slices
CASES = ((0.1, r"(a)  $\mathit{Oh} = 0.1$"), (1.0, r"(b)  $\mathit{Oh} = 1$"))
CURVES = ((0.1, BLUE, None), (0.2, RED, DASH_LONG), (0.3, BLACK, DASH_DOT), (0.4, MAGENTA, DASH_DOTTED))
LEVELS = ((0.1, BLUE, None), (0.2, RED, DASH_LONG), (0.3, BLACK, DASH_DOT))
STATIC = 0.204                              # static threshold of a conducting drop (Dubash and Mestel 2007)
TP = np.logspace(-1, 1, 161)
PLAIN = FuncFormatter(lambda v, _: "%g" % v)


def table(name):
    return list(csv.DictReader(open(os.path.join(STUDY, name))))


def learning_curve(X, D, use_idx, Xt, Dt, target, sizes):
    """rms error on the test runs for models fitted to the first n runs with a known peak."""
    out = []
    for n in sizes:
        k = use_idx[:n]
        gp = sg.fit(sg.to_unit(X[k]), sg.TARGETS[target][0](D[k], X[k]))
        m, _ = sg.predict_D(gp, target, Xt)
        out.append(float(np.sqrt(np.mean((m - Dt)**2))))
    return np.array(out)


def fig_test(runs, X, D, use, test, inside, target):
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2), gridspec_kw={"wspace": 0.32})
    ax = axes[0]
    loo, tst = table("leaveOneOut.csv"), table("testPredictions.csv")
    ax.plot([0, 0.5], [0, 0.5], color=BLACK, lw=1.0)
    ax.plot([float(r["Dmax"]) for r in loo], [float(r["predicted"]) for r in loo], ls="none",
            marker="o", ms=7, mfc="none", mec=BLUE, mew=1.6, label="fit runs, leave-one-out")
    ax.plot([float(r["Dmax"]) for r in tst], [float(r["predicted"]) for r in tst], ls="none",
            marker="s", ms=6.5, mfc=RED, mec=RED, label="test runs")
    ax.set_xlim(0, 0.5)
    ax.set_ylim(0, 0.5)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$D_{\max}$ of the run")
    ax.set_ylabel(r"$D_{\max}$ of the model")
    ax.set_title("(a)", loc="left", pad=8)
    # legend above the panel, so that it does not cover any run
    fig.legend(handles=ax.get_legend_handles_labels()[0], frameon=False, loc="lower center",
               bbox_to_anchor=(0.30, 0.95), ncol=2, handletextpad=0.3, columnspacing=1.6)
    style(ax)

    ax = axes[1]
    use_idx = np.where(use)[0]
    sel = test & inside
    num = np.array([int(r[1:]) for r in runs])
    ends = [int((use & (num < n)).sum()) for n in (40, 55)]      # runs of the fit in sets 1 and 1+2
    sizes = sorted(set([n for n in range(10, len(use_idx), 5)] + ends + [len(use_idx)]))
    rms = learning_curve(X, D, use_idx, X[sel], D[sel], target, sizes)
    ax.semilogy(sizes, rms, color=BLUE, lw=2.2)
    for x0, x1, label in ((sizes[0], ends[0], "first set"), (ends[0], ends[1], "second"),
                          (ends[1], sizes[-1], "third")):
        ax.text(0.5 * (x0 + x1), 0.078, label, ha="center", va="center", fontsize=15)
    for x in ends:
        ax.axvline(x, color="0.45", lw=1.0, dashes=(4, 3))
    ax.set_xlabel("Number of runs in the fit")
    ax.set_ylabel(r"rms error of $D_{\max}$, test runs")
    ax.set_title("(b)", loc="left", pad=8)
    ax.set_ylim(0.003, 0.1)
    ax.yaxis.set_major_formatter(PLAIN)
    ax.yaxis.set_minor_formatter(NullFormatter())
    style(ax, minor_y=False)
    save(fig, "surrogateTest.pdf")
    return dict(zip(sizes, rms))


def running_max(m, s):
    """Mean and standard deviation at the running maximum of the mean along the pulse length."""
    j = np.arange(len(m))
    for k in range(1, len(m)):
        j[k] = k if m[k] >= m[j[k - 1]] else j[k - 1]
    return m[j], s[j]


def slice_points(ca, oh, tp):
    return np.column_stack((np.full_like(tp, ca), np.full_like(tp, oh), np.full_like(tp, LAM), tp))


def fig_pulse(gp, target):
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.9), gridspec_kw={"wspace": 0.26})
    handles, change = [], 0.0
    for ax, (oh, title) in zip(axes, CASES):
        for ca, col, dash in CURVES:
            raw, s = sg.predict_D(gp, target, slice_points(ca, oh, TP))
            m, s = running_max(raw, s)
            change = max(change, float(np.max(m - raw)))
            keep = np.cumsum(m > sg.D_EDGE) == 0          # up to the edge of the range
            kw = {} if dash is None else {"dashes": dash}
            ax.fill_between(TP[keep], (m - s)[keep], (m + s)[keep], color=col, alpha=0.15, lw=0)
            line, = ax.semilogx(TP[keep], m[keep], color=col, lw=2.2, **kw)
            line.set_label(r"$Ca_E = %.1f$" % ca)
            if ax is axes[0]:
                handles.append(line)
        ax.set_xlim(0.1, 10)
        ax.set_ylim(0, 0.45)
        ax.set_xlabel(r"Pulse length $t_p/t_{ic}$")
        ax.set_ylabel(r"Peak deformation $D_{\max}$")
        ax.set_title(title, loc="left", pad=8)
        ax.xaxis.set_major_formatter(PLAIN)
        style(ax, minor_x=False)
    fig.legend(handles=handles, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.97),
               ncol=4, handlelength=2.6, columnspacing=1.6)
    save(fig, "peakAgainstPulse.pdf")
    print("largest change of D_max by the running maximum on the curves: %.4f" % change)


def fig_safe(gp, target):
    ca = np.linspace(0.05, 0.5, 91)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.9), gridspec_kw={"wspace": 0.26})
    handles = []
    for ax, (oh, title) in zip(axes, CASES):
        T, C = np.meshgrid(TP, ca)
        pts = np.column_stack((C.ravel(), np.full(C.size, oh), np.full(C.size, LAM), T.ravel()))
        raw = sg.predict_D(gp, target, pts)[0].reshape(C.shape)
        m = np.maximum.accumulate(raw, axis=1)             # running maximum along the pulse length
        print("Oh = %g: largest change of D_max by the running maximum below D = %.2f: %.4f"
              % (oh, sg.D_EDGE, float(np.max((m - raw)[m < sg.D_EDGE]))))
        ax.contourf(T, C, m, levels=[sg.D_EDGE, 1e9], colors=["0.88"])
        for level, col, dash in LEVELS:
            cs = ax.contour(T, C, m, levels=[level], colors=[col], linewidths=2.2)
            if dash is not None:
                for coll in (cs.collections if hasattr(cs, "collections") else [cs]):
                    coll.set_dashes([(0, dash)])
            if ax is axes[0]:
                line, = ax.plot([], [], color=col, lw=2.2, **({} if dash is None else {"dashes": dash}))
                line.set_label(r"$D_{\max} = %g$" % level)
                handles.append(line)
        ax.set_xscale("log")
        ax.set_xlim(0.1, 10)
        ax.set_ylim(0.05, 0.5)
        ax.set_xlabel(r"Pulse length $t_p/t_{ic}$")
        ax.set_ylabel(r"Pulse strength $Ca_E$")
        ax.set_title(title, loc="left", pad=8)
        ax.xaxis.set_major_formatter(PLAIN)
        ax.axhline(STATIC, color="0.35", lw=1.0, dashes=(2, 2), zorder=1)
        ax.text(0.112, STATIC + 0.008, "static threshold", ha="left", va="bottom", fontsize=15,
                color="0.25")
        style(ax, minor_x=False, grid=False)
    handles.append(Patch(facecolor="0.88", edgecolor="none", label=r"$D_{\max} > %g$" % sg.D_EDGE))
    fig.legend(handles=handles, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.97),
               ncol=4, handlelength=2.6, columnspacing=1.6)
    save(fig, "safePulses.pdf")


def main():
    target = json.load(open(os.path.join(STUDY, "model.json")))["target"]
    runs, X, D, inside, test, _, _ = sg.load(os.path.join(STUDY, "results.csv"))
    use = ~test & inside
    gp = sg.fit(sg.to_unit(X[use]), sg.TARGETS[target][0](D[use], X[use]))
    curve = fig_test(runs, X, D, use, test, inside, target)
    print("test error against the number of runs:", " ".join("%d: %.4f" % kv for kv in curve.items()))
    fig_pulse(gp, target)
    fig_safe(gp, target)


if __name__ == "__main__":
    main()

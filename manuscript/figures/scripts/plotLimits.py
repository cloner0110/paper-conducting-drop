#!/usr/bin/env python3
"""Figure of the peak deformation of the runs against two linear models of the drop.

Usage (from the repository root):
  .venv/bin/python manuscript/figures/scripts/plotLimits.py

Reads studies/07-pulseMap/results.csv and uses the runs with a known peak (fit and test runs),
not the regression model. The peak deformation is divided by 9/16 Ca_E, the steady deformation
of a conducting drop in a weak field.
  (a) runs with Oh < 0.2 against t_p/t_ic, with the peak of a linear oscillator without
      damping. Its frequency w is that of the second mode of an inviscid drop in an inviscid
      liquid of the same density, w^2 = 24 gamma / (5 rho a^3), and its steady value is
      9/16 Ca_E. A rectangular pulse then gives D_max = 9/8 Ca_E sin(w t_p / 2) for w t_p < pi
      and 9/8 Ca_E for longer pulses.
  (b) runs with Oh > 1.5 against t_p/tau, with the exponential approach of creeping flow,
      D_max = 9/16 Ca_E (1 - exp(-t_p/tau)), tau from Esmaeeli and Sharifi (2011).
The symbols separate the runs with D_max below and above 0.1. Runs with D_max below 0.01 are
left out, because the uncertainty of the deformation of a weakly deformed drop, 0.004, is a
large part of such a peak.
Writes manuscript/figures/limitModels.pdf and prints the numbers quoted in the paper.
"""
import csv
import os

import numpy as np
from matplotlib.ticker import FuncFormatter, NullFormatter

from figstyle import BLACK, BLUE, RED, ROOT, plt, save, style

RESULTS = os.path.join(ROOT, "studies", "07-pulseMap", "results.csv")
OMEGA = np.sqrt(24.0 / 5.0)          # frequency of the second mode times t_ic, equal densities
SMALL = 0.1                          # runs below this peak deformation are called weakly deformed
FLOOR = 0.01                         # runs below this peak deformation are left out
LOW, HIGH = 0.2, 1.5                 # Oh below LOW: inertial runs; above HIGH: viscous runs
PLAIN = FuncFormatter(lambda v, _: "%g" % v)


def load():
    rows = [r for r in csv.DictReader(open(RESULTS)) if r["inRange"] == "1" and r.get("shed", "0") != "1"]
    out = [r for r in rows if float(r["Dmax"]) < FLOOR]
    print("%d runs with a known peak; %d left out with D_max below %g: %s"
          % (len(rows), len(out), FLOOR, ", ".join("%s (Oh %.2f, D_max %.4f)" % (r["run"], float(r["Oh"]), float(r["Dmax"])) for r in out)))
    rows = [r for r in rows if float(r["Dmax"]) >= FLOOR]
    return {k: np.array([float(r[k]) for r in rows]) for k in ("CaE", "Oh", "lam", "tpIc", "Dtp", "Dmax", "tmaxIc")}


def oscillator(tp):
    """Peak of the undamped oscillator under a pulse of length tp (in t_ic), over 9/16 Ca_E."""
    return 2.0 * np.sin(0.5 * np.minimum(OMEGA * tp, np.pi))


def tau(oh, lam):
    """Time constant of Esmaeeli and Sharifi (2011) in units of t_ic."""
    return oh * (19 * lam + 16) * (2 * lam + 3) / (40 * (lam + 1))


def span(v):
    return "%.2f to %.2f, mean %.2f" % (v.min(), v.max(), v.mean())


def main():
    d = load()
    ca, oh, lam, tp, D, tmax, Dtp = (d[k] for k in ("CaE", "Oh", "lam", "tpIc", "Dmax", "tmaxIc", "Dtp"))
    y = D / (9.0 / 16.0 * ca)
    small = D < SMALL
    low, high = oh < LOW, oh > HIGH
    after = tmax > tp

    print("frequency of the second mode: w t_ic = %.3f, half period %.2f t_ic, quarter period %.2f t_ic"
          % (OMEGA, np.pi / OMEGA, 0.5 * np.pi / OMEGA))
    print("short pulse on the undamped oscillator: D_max = %.3f Ca_E t_p/t_ic" % (9.0 / 16.0 * OMEGA))
    for ratio in (1.1, 1.2):         # frequency with unequal densities, w^2 ~ 1 / (3 rho_d + 2 rho_c)
        print("drop %.0f%% denser than the surrounding liquid: frequency lower by %.1f%%"
              % (100 * (ratio - 1), 100 * (1 - np.sqrt(5.0 / (3 * ratio + 2)))))
    r = y / oscillator(tp)
    print("Oh < %.1f: %d runs, Oh from %.3f to %.3f" % (LOW, low.sum(), oh[low].min(), oh[low].max()))
    print("  D_max < %.1f (%d runs): run over oscillator %s; t_p from %.2f to %.2f"
          % (SMALL, (low & small).sum(), span(r[low & small]), tp[low & small].min(), tp[low & small].max()))
    for name, k in (("Oh < 0.1", low & small & (oh < 0.1)), ("Oh >= 0.1", low & small & (oh >= 0.1))):
        print("    of these, %s (%d runs, Oh %.3f to %.3f): run over oscillator %s"
              % (name, k.sum(), oh[k].min(), oh[k].max(), span(r[k])))
    print("  D_max >= %.1f (%d runs): run over oscillator %s" % (SMALL, (low & ~small).sum(), span(r[low & ~small])))
    below, above = low & ~small & (r < 1), low & ~small & (r >= 1)
    print("    %d below the oscillator (%s; t_p %.2f to %.2f)" % (below.sum(), span(r[below]), tp[below].min(), tp[below].max()))
    print("    %d above the oscillator (%s; t_p %.2f to %.2f, Ca_E %.2f to %.2f)"
          % (above.sum(), span(r[above]), tp[above].min(), tp[above].max(), ca[above].min(), ca[above].max()))
    print("  peak before the end of the pulse: %d runs at all Oh" % (~after).sum())
    k = low & ~after
    print("  peak before the end of the pulse (%d runs): Ca_E from %.2f to %.2f, t_p from %.2f to %.2f,"
          % (k.sum(), ca[k].min(), ca[k].max(), tp[k].min(), tp[k].max()))
    print("    time of the peak from %.2f to %.2f t_ic, D_max over 9/16 Ca_E %s" % (tmax[k].min(), tmax[k].max(), span(y[k])))
    for i in np.where(k)[0][np.argsort(ca[k])]:
        print("      Ca_E %.3f Oh %.3f: peak %.3f at %.2f t_ic" % (ca[i], oh[i], D[i], tmax[i]))
    k = low & after & (tp < 0.5)
    print("  peak after the pulse and t_p < 0.5 (%d runs): delay of the peak after the end of the pulse %s t_ic"
          % (k.sum(), span((tmax - tp)[k])))
    x = tp / tau(oh, lam)
    r = y / (1.0 - np.exp(-x))
    print("Oh > %.1f: %d runs, Oh from %.2f to %.2f, t_p/tau from %.2f to %.2f"
          % (HIGH, high.sum(), oh[high].min(), oh[high].max(), x[high].min(), x[high].max()))
    print("  D_max < %.1f (%d runs): run over relaxation model %s" % (SMALL, (high & small).sum(), span(r[high & small])))
    print("  D_max >= %.1f (%d runs): run over relaxation model %s" % (SMALL, (high & ~small).sum(), span(r[high & ~small])))
    k = high & (x < 0.3)
    print("  t_p/tau < 0.3 (%d runs): D_max over the deformation at the end of the pulse %s" % (k.sum(), span((D / Dtp)[k])))
    k = high & (x >= 0.3)
    print("  t_p/tau >= 0.3 (%d runs): D_max over the deformation at the end of the pulse %s" % (k.sum(), span((D / Dtp)[k])))
    mid = ~low & ~high
    print("Oh from %.1f to %.1f: %d runs, run over oscillator %s; run over relaxation model %s"
          % (LOW, HIGH, mid.sum(), span((y / oscillator(tp))[mid]), span(r[mid])))

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2), gridspec_kw={"wspace": 0.30})
    marks = ((small, BLUE, "o", r"runs with $D_{\max} < 0.1$"), (~small, RED, "s", r"runs with $D_{\max} \geq 0.1$"))
    handles = []
    for ax, band, xs, xx, model, xlabel, title in (
            (axes[0], low, tp, np.logspace(-1, np.log10(12), 400), oscillator, r"Pulse length $t_p/t_{ic}$",
             r"(a)  $\mathit{Oh} < 0.2$, oscillator"),
            (axes[1], high, x, np.logspace(np.log10(0.05), np.log10(6), 400), lambda v: 1.0 - np.exp(-v),
             r"Pulse length $t_p/\tau$", r"(b)  $\mathit{Oh} > 1.5$, relaxation")):
        line, = ax.loglog(xx, model(xx), color=BLACK, lw=1.6, label="linear model")
        for sel, col, marker, label in marks:
            h, = ax.loglog(xs[band & sel], y[band & sel], ls="none", marker=marker, ms=7, mfc="none",
                           mec=col, mew=1.6, label=label)
            if ax is axes[0]:
                handles.append(h)
        if ax is axes[0]:
            handles.append(line)
        ax.set_xlim(xx[0], xx[-1])
        ax.set_ylim(0.05, 5)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(r"$D_{\max}\,/\,(9\,Ca_E/16)$")
        ax.set_title(title, loc="left", pad=8)
        for a in (ax.xaxis, ax.yaxis):
            a.set_major_formatter(PLAIN)
            a.set_minor_formatter(NullFormatter())
        style(ax, minor_x=False, minor_y=False)
    fig.legend(handles=handles, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.97), ncol=3,
               handletextpad=0.3, columnspacing=1.8)
    save(fig, "limitModels.pdf")


if __name__ == "__main__":
    main()

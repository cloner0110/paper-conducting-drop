#!/usr/bin/env python3
"""Figure of the peak deformation of drops of different sizes under the same pulse.

Usage (from the repository root, after studies/07-pulseMap/surrogate.py):
  .venv/bin/python manuscript/figures/scripts/plotDropSize.py

An example with fixed liquids, so that the radius of the drop is the only thing that changes.
The values are chosen for illustration (water in an oil ten times as viscous) and are not taken
from an experiment:
  density of both liquids 1000 kg/m^3, viscosity of the oil 10 mPa s and of the drop 1 mPa s
  (lambda = 0.1), interfacial tension 25 mN/m, relative permittivity of the oil 2.2.
For a field E and a pulse length t_p the radius a sets all the groups of the map:
  Ca_E = eps_c E^2 a / gamma,  Oh = mu_c / sqrt(rho gamma a),  t_ic = sqrt(rho a^3 / gamma).
The peak deformation is that of the regression model (the same Gaussian process as
surrogate.py), replaced by its running maximum over shorter pulses as in plotSurrogate.py. Only
radii for which all groups are inside the ranges of the map are drawn.
  (a) peak deformation against the radius for one field and three pulse lengths, and for a
      pulse of ten inertio-capillary times, with a band of one standard deviation of the model
  (b) longest pulse that keeps the peak deformation below 0.2, against the radius, for three
      fields
Writes manuscript/figures/dropSize.pdf and prints the numbers quoted in the paper.
"""
import json
import os
import sys
import warnings

import numpy as np
from matplotlib.ticker import FuncFormatter, NullFormatter

from figstyle import BLACK, BLUE, DASH_DOT, DASH_DOTTED, DASH_LONG, MAGENTA, RED, ROOT, plt, save, style

STUDY = os.path.join(ROOT, "studies", "07-pulseMap")
sys.path.insert(0, STUDY)
import design  # noqa: E402
import surrogate as sg  # noqa: E402

warnings.filterwarnings("ignore")

RHO, MU_C, MU_D, GAMMA = 1000.0, 10e-3, 1e-3, 25e-3      # kg/m^3, Pa s, Pa s, N/m
EPS_C = 2.2 * 8.8541878128e-12                            # F/m
LAM = MU_D / MU_C
STATIC = 0.204                       # static threshold of a conducting drop (Dubash and Mestel 2007)
FIELD = 1.0e6                        # V/m, field of panel (a)
PULSES = ((0.3e-3, BLUE, None), (1.0e-3, RED, DASH_LONG), (3.0e-3, BLACK, DASH_DOT))     # s
FIELDS = ((0.75e6, BLUE, None), (1.0e6, RED, DASH_LONG), (1.5e6, BLACK, DASH_DOT))       # V/m
LIMIT = 0.2                          # limit D_s of panel (b)
(CA_LO, CA_HI), (OH_LO, OH_HI), (TP_LO, TP_HI) = [design.RANGES[k][1:3] for k in (0, 1, 3)]
PLAIN = FuncFormatter(lambda v, _: "%g" % v)


def groups(a, field):
    """Electric capillary number, Ohnesorge number and inertio-capillary time (s) of radius a (m)."""
    return EPS_C * field**2 * a / GAMMA, MU_C / np.sqrt(RHO * GAMMA * a), np.sqrt(RHO * a**3 / GAMMA)


def radii(field, n=241):
    """Radii for which Ca_E and Oh are inside the ranges of the map."""
    lo = max(CA_LO * GAMMA / (EPS_C * field**2), MU_C**2 / (RHO * GAMMA * OH_HI**2))
    hi = min(CA_HI * GAMMA / (EPS_C * field**2), MU_C**2 / (RHO * GAMMA * OH_LO**2))
    return np.logspace(np.log10(lo), np.log10(hi), n)


def history(gp, target, a, field, n=161):
    """Running maximum of the model along the pulse length, for every radius.

    Returns the pulse lengths in t_ic (the same for all radii), the running maximum and the
    standard deviation of the model where this maximum is reached, both of shape (radii, n).
    """
    ca, oh, _ = groups(a, field)
    tq = np.logspace(np.log10(TP_LO), np.log10(TP_HI), n)
    A, T = np.meshgrid(np.arange(len(a)), tq, indexing="ij")
    pts = np.column_stack((ca[A.ravel()], oh[A.ravel()], np.full(A.size, LAM), T.ravel()))
    m, s = (v.reshape(A.shape) for v in sg.predict_D(gp, target, pts))
    j = np.zeros_like(A)
    for k in range(1, n):
        j[:, k] = np.where(m[:, k] >= np.take_along_axis(m, j[:, k - 1:k], 1)[:, 0], k, j[:, k - 1])
    return tq, np.take_along_axis(m, j, 1), np.take_along_axis(s, j, 1)


def at_pulse(tq, m, s, x):
    """Model at the pulse length x (in t_ic, one value per radius); nan outside the range."""
    out = np.full((2, len(x)), np.nan)
    for i, xi in enumerate(x):
        if TP_LO <= xi <= TP_HI:
            out[:, i] = np.interp(np.log(xi), np.log(tq), m[i]), np.interp(np.log(xi), np.log(tq), s[i])
    return out


def main():
    target = json.load(open(os.path.join(STUDY, "model.json")))["target"]
    runs, X, D, inside, test, _, _ = sg.load(os.path.join(STUDY, "results.csv"))
    use = ~test & inside
    gp = sg.fit(sg.to_unit(X[use]), sg.TARGETS[target][0](D[use], X[use]))

    print("liquids: rho %g kg/m^3, mu_c %g mPa s, mu_d %g mPa s (lambda %g), gamma %g mN/m, eps_c %.1f eps_0"
          % (RHO, 1e3 * MU_C, 1e3 * MU_D, LAM, 1e3 * GAMMA, EPS_C / 8.8541878128e-12))
    for a in (0.1e-3, 0.3e-3, 1.0e-3):
        _, oh, tic = groups(a, FIELD)
        print("  radius %.1f mm: t_ic %.2f ms, Oh %.3f, field at the static threshold %.0f kV/m"
              % (1e3 * a, 1e3 * tic, oh, 1e-3 * np.sqrt(STATIC * GAMMA / (EPS_C * a))))

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.0), gridspec_kw={"wspace": 0.30})
    ax = axes[0]
    a = radii(FIELD)
    ca, oh, tic = groups(a, FIELD)
    a_static = STATIC * GAMMA / (EPS_C * FIELD**2)
    print("panel (a): field %.0f kV/m; radius from %.0f to %.0f um; Ca_E %.2f to %.2f; Oh %.3f to %.3f; "
          "t_ic %.2f to %.2f ms; static threshold at a radius of %.0f um"
          % (1e-3 * FIELD, 1e6 * a[0], 1e6 * a[-1], ca[0], ca[-1], oh[0], oh[-1], 1e3 * tic[0], 1e3 * tic[-1],
             1e6 * a_static))
    tq, m, s = history(gp, target, a, FIELD)
    curves = [(tp / tic, col, dash, r"$t_p = %g$ ms" % (1e3 * tp), "t_p %g ms" % (1e3 * tp)) for tp, col, dash in PULSES]
    curves.append((np.full(len(a), TP_HI), MAGENTA, DASH_DOTTED, r"$t_p = 10\,t_{ic}$", "t_p 10 t_ic"))
    for x, col, dash, label, name in curves:
        mm, ss = at_pulse(tq, m, s, x)
        ok = np.isfinite(mm)
        top = np.nanargmax(mm)
        over = ok & (mm > sg.D_EDGE)
        print("  %s: drawn for radii %.0f to %.0f um; largest D_max %.3f at %.0f um (Ca_E %.2f, Oh %.2f, t_p/t_ic %.2f); "
              "D_max at the largest radius %.3f; %s"
              % (name, 1e6 * a[ok][0], 1e6 * a[ok][-1], mm[top], 1e6 * a[top], ca[top], oh[top], x[top], mm[ok][-1],
                 "above %.1f for radii %.0f to %.0f um" % (sg.D_EDGE, 1e6 * a[over][0], 1e6 * a[over][-1]) if over.any()
                 else "never above %.1f" % sg.D_EDGE))
        for d in (0.1, 0.2):
            k = ok & (mm > d)
            if k.any():
                print("      above %.1f for radii %.0f to %.0f um" % (d, 1e6 * a[k][0], 1e6 * a[k][-1]))
        mm = np.where(mm > sg.D_EDGE, np.nan, mm)
        kw = {} if dash is None else {"dashes": dash}
        ax.fill_between(1e6 * a, mm - ss, mm + ss, color=col, alpha=0.15, lw=0)
        ax.semilogx(1e6 * a, mm, color=col, lw=2.2, label=label, **kw)
    ax.axvline(1e6 * a_static, color="0.35", lw=1.0, dashes=(2, 2), zorder=1)
    ax.text(1.04e6 * a_static, 0.006, "static threshold", ha="left", va="bottom", fontsize=15, color="0.25")
    ax.set_xlim(1e6 * a[0], 1e6 * a[-1])
    ax.set_ylim(0, 0.45)
    ax.set_xlabel(r"Drop radius $a$ ($\mu$m)")
    ax.set_ylabel(r"Peak deformation $D_{\max}$")
    ax.set_title(r"(a)  $E = %g$ kV/m" % (1e-3 * FIELD), loc="left", pad=8)
    ax.legend(frameon=False, loc="upper left", handlelength=2.4, borderaxespad=0.3, labelspacing=0.3)
    ax.xaxis.set_major_formatter(PLAIN)
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xticks([100, 200, 400])
    style(ax, minor_x=False)

    ax = axes[1]
    shortest = []
    for field, col, dash in FIELDS:
        a = radii(field)
        ca, oh, tic = groups(a, field)
        tq, m, _ = history(gp, target, a, field, n=401)
        first = np.argmax(m > LIMIT, axis=1)
        ok = (m > LIMIT).any(axis=1) & (first > 0)
        safe = np.where(ok, tq[first] * tic, np.nan)
        k = np.nanargmin(safe)
        print("panel (b): field %.0f kV/m: radius %.0f to %.0f um (Oh %.3f to %.3f); a longest safe pulse exists from %.0f um "
              "(Ca_E %.3f); shortest %.2f ms at %.0f um (Ca_E %.2f, t_p/t_ic %.2f); at the largest radius %.2f ms; "
              "E^2 t_p there %.3g V^2 s/m^2"
              % (1e-3 * field, 1e6 * a[0], 1e6 * a[-1], oh[0], oh[-1], 1e6 * a[ok][0], ca[ok][0], 1e3 * safe[k], 1e6 * a[k],
                 ca[k], safe[k] / tic[k], 1e3 * safe[ok][-1], field**2 * safe[ok][-1]))
        shortest.append(safe[k])
        print("      radius at the static threshold %.0f um; t_ic of the drop with Ca_E = 0.25: %.2f ms"
              % (1e6 * STATIC * GAMMA / (EPS_C * field**2), 1e3 * groups(0.25 * GAMMA / (EPS_C * field**2), field)[2]))
        kw = {} if dash is None else {"dashes": dash}
        ax.loglog(1e6 * a, 1e3 * safe, color=col, lw=2.2, label=r"$E = %g$ kV/m" % (1e-3 * field), **kw)
    print("shortest safe pulse at %.0f kV/m over that at %.0f kV/m: %.1f (field ratio %.1f, its cube %.1f)"
          % (1e-3 * FIELDS[0][0], 1e-3 * FIELDS[-1][0], shortest[0] / shortest[-1], FIELDS[-1][0] / FIELDS[0][0],
             (FIELDS[-1][0] / FIELDS[0][0])**3))
    ax.set_xlim(80, 1300)
    ax.set_ylim(0.1, 10)
    ax.set_xlabel(r"Drop radius $a$ ($\mu$m)")
    ax.set_ylabel(r"Longest safe pulse (ms)")
    ax.set_title(r"(b)  $D_s = %g$" % LIMIT, loc="left", pad=8)
    ax.legend(frameon=False, loc="lower right", handlelength=2.4, borderaxespad=0.3, labelspacing=0.3)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(PLAIN)
        axis.set_minor_formatter(NullFormatter())
    style(ax, minor_x=False, minor_y=False)
    save(fig, "dropSize.pdf")


if __name__ == "__main__":
    main()

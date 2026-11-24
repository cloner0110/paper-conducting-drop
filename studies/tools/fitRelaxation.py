#!/usr/bin/env python3
"""Fit the capillary relaxation time from D.csv files.

Usage: python3 fitRelaxation.py <D.csv> [<D.csv> ...] [--tauTheory 0.21875]

Model: D(t) = D_eq + (D_0 - D_eq) exp(-t/tau). For each tau on a fine
logarithmic grid the model is linear in D_eq and (D_0 - D_eq), so those two are
found by least squares and the tau with the smallest residual is kept. A
second fit with D_eq = 0 is also reported, which is the better estimate when
the record is short compared with tau.
"""
import csv
import sys

import numpy as np


def load(path):
    with open(path) as f:
        rows = [r for r in csv.DictReader(f)]
    t = np.array([float(r["t"]) for r in rows])
    D = np.array([float(r["D"]) for r in rows])
    ok = np.isfinite(D)
    return t[ok], D[ok]


def fit(t, D, free_eq=True):
    best = None
    for tau in np.logspace(-3, 2, 4000):
        e = np.exp(-t / tau)
        A = np.vstack([np.ones_like(t), e]).T if free_eq else e[:, None]
        coef = np.linalg.lstsq(A, D, rcond=-1)[0]
        res = np.sum((A @ coef - D) ** 2)
        if best is None or res < best[0]:
            best = (res, tau, coef)
    res, tau, coef = best
    d_eq = coef[0] if free_eq else 0.0
    return tau, d_eq, np.sqrt(res / len(t))


def main():
    args = sys.argv[1:]
    tau_th = 0.21875
    if "--tauTheory" in args:
        i = args.index("--tauTheory")
        tau_th = float(args[i + 1])
        del args[i:i + 2]
    print("{:<55} {:>7} {:>8} {:>8} {:>9} {:>8} {:>8}".format(
        "case", "t_end", "tau", "tau/th", "D_eq", "tau0", "tau0/th"))
    for path in args:
        t, D = load(path)
        tau, d_eq, _ = fit(t, D, True)
        tau0, _, _ = fit(t, D, False)
        name = path.replace("/D.csv", "").split("/")[-1]
        print("{:<55} {:7.3f} {:8.4f} {:8.2f} {:9.5f} {:8.4f} {:8.2f}".format(
            name, t[-1], tau, tau / tau_th, d_eq, tau0, tau0 / tau_th))


if __name__ == "__main__":
    main()

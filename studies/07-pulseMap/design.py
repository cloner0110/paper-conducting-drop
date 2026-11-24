#!/usr/bin/env python3
"""First set of runs for the map of the peak deformation: a space-filling sample of the inputs.

Usage (from the repository root, laptop):
  .venv/bin/python studies/07-pulseMap/design.py [--n 40] [--seed 20261123]

The four inputs and their ranges (Table 1 of the manuscript):
  Ca_E      0.05 to 0.5    linear scale
  Oh        0.05 to 3      logarithmic scale
  lambda    0.01 to 1      logarithmic scale
  t_p/t_ic  0.1 to 10      logarithmic scale

A Latin hypercube puts n points in the unit cube so that each input is covered evenly: the range
of every input is cut into n slices and each slice is used exactly once. scipy then shuffles the
slices to spread the points evenly in all four directions together (option "random-cd").

Writes batches/batch00.csv (the points) and jobs_batch00.txt (one case per line for pool.sh).
With --test N it writes a test set of N random points instead (batches/test00.csv, runs t000, ...).
Each case runs to t_p + 3 t_ic at most; runCase.sh with WATCH=1 stops it earlier, once the peak
is known or the drop leaves the fine mesh.
"""
import argparse
import csv
import os

import numpy as np
from scipy.stats import qmc

HERE = os.path.dirname(os.path.abspath(__file__))
RANGES = (("CaE", 0.05, 0.5, "lin"), ("Oh", 0.05, 3.0, "log"), ("lam", 0.01, 1.0, "log"),
          ("tpIc", 0.1, 10.0, "log"))
CELLS = 40           # cells per radius
AFTER = 3.0          # longest time after the pulse, in t_ic


def to_inputs(u):
    """Map points of the unit cube to the inputs (linear or logarithmic scale)."""
    cols = []
    for k, (_, lo, hi, scale) in enumerate(RANGES):
        if scale == "log":
            cols.append(lo * (hi / lo) ** u[:, k])
        else:
            cols.append(lo + (hi - lo) * u[:, k])
    return np.column_stack(cols)


def job_line(name, ca, oh, lam, tp):
    setup = ("python3 ../tools/setupCase.py runs/%s --Ca %.5g --Oh %.5g --lam %.5g --sgmD 1e6 "
             "--sgmC 100 --cpr %d --tpIc %.5g --tendIc %.5g --writeIc 0.05 --np 1 "
             "--curvature levelSet --levelSet \"nRedistanceIter 40;\" > /dev/null"
             % (name, ca, oh, lam, CELLS, tp, tp + AFTER))
    return "%s && ../tools/runCase.sh runs/%s 1" % (setup, name)


def write_batch(batch, first, X, prefix="m"):
    """Write the points and the job file of one batch; runs are named m000, m001, ..."""
    os.makedirs(os.path.join(HERE, "batches"), exist_ok=True)
    names = ["%s%03d" % (prefix, first + i) for i in range(len(X))]
    with open(os.path.join(HERE, "batches", batch + ".csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run"] + [r[0] for r in RANGES])
        for name, row in zip(names, X):
            w.writerow([name] + ["%.5g" % v for v in row])
    with open(os.path.join(HERE, "jobs_" + batch + ".txt"), "w") as f:
        f.write("# %s: %d runs, %d cells per radius, level-set curvature with 40 redistance steps\n"
                % (batch, len(X), CELLS))
        # longest pulses first, so that the long runs do not all end up at the back of the queue
        for i in np.argsort(-X[:, 3]):
            f.write(job_line(names[i], *X[i]) + "\n")
    return names


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--n", type=int, default=40)
    p.add_argument("--seed", type=int, default=20261123)
    p.add_argument("--test", type=int, default=0,
                   help="write a test set of this many random points instead (runs t000, ...)")
    a = p.parse_args()
    if a.test:
        # Test set: points drawn at random in the same ranges, never shown to the regression.
        X = to_inputs(np.random.default_rng(a.seed).random((a.test, len(RANGES))))
        write_batch("test00", 0, X, prefix="t")
        print("test00: %d runs, sum of (t_p + %.0f) = %.0f t_ic at most"
              % (len(X), AFTER, (X[:, 3] + AFTER).sum()))
        return
    sampler = qmc.LatinHypercube(d=len(RANGES), optimization="random-cd", seed=a.seed)
    X = to_inputs(sampler.random(a.n))
    write_batch("batch00", 0, X)
    print("batch00: %d runs" % len(X))
    for (name, lo, hi, _), col in zip(RANGES, X.T):
        print("  %-5s %.3g to %.3g (range %.3g to %.3g)" % (name, col.min(), col.max(), lo, hi))
    print("  sum of (t_p + %.0f) = %.0f t_ic at most" % (AFTER, (X[:, 3] + AFTER).sum()))


if __name__ == "__main__":
    main()

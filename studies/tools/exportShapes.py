#!/usr/bin/env python3
"""Volume fraction in the uniform block of the mesh at chosen times, for plots of the shape.

Usage:
    python3 exportShapes.py <caseDir> <t1> [<t2> ...]        (times in units of t_ic)

Writes <caseDir>/shapes.npz with
    x, r     cell centres of the block |x| < 0.2, r < 0.2 (the drop radius is 0.1)
    t        stored times closest to the requested ones, in units of t_ic
    alpha    volume fraction, alpha[time, r, x]
The interface is the contour alpha = 0.5.
"""
import os
import sys

import numpy as np

from deformation import read_field, read_internal, time_dirs


def main():
    case = sys.argv[1]
    want = [float(v) for v in sys.argv[2:]]
    tic = None
    for line in open(os.path.join(case, "caseParameters")):
        parts = line.split()
        if parts and parts[0] == "tic":
            tic = float(parts[1])

    C = read_internal(os.path.join(case, "0", "C"), vector=True)
    x, r = np.round(C[:, 0], 9), np.round(C[:, 1], 9)
    box = (np.abs(x) < 0.2) & (r < 0.2)
    xs, rs = np.unique(x[box]), np.unique(r[box])
    ix, ir = np.searchsorted(xs, x[box]), np.searchsorted(rs, r[box])

    dirs = time_dirs(case)
    tvals = np.array([float(d) for d in dirs]) / tic
    fields, used = [], []
    for w in want:
        k = int(np.argmin(np.abs(tvals - w)))
        a = read_field(case, dirs[k], "alpha.phase1")
        g = np.zeros((len(rs), len(xs)))
        g[ir, ix] = a[box]
        fields.append(g)
        used.append(tvals[k])
    np.savez_compressed(os.path.join(case, "shapes.npz"), x=xs, r=rs, t=np.array(used),
                        alpha=np.array(fields))
    print("shapes.npz:", len(xs), "x", len(rs), "cells, t/t_ic =",
          " ".join("%.3f" % v for v in used))


if __name__ == "__main__":
    main()

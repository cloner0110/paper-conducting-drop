#!/usr/bin/env python3
"""Deformation of the drop from the interfaces stored by a Basilisk run.

Usage:
    python3 interfaceDeformation.py <basiliskRunDir> <outputDir>

A Basilisk run of pulsedDrop.c writes the interface as line segments to `shape-<t>` every
`dtshape`. This script measures on each of them

    L   the half-length, where the interface meets the axis (y = 0),
    B   the equatorial radius, where the interface meets the plane x = 0,

and D = (L - B)/(L + B), which is how the OpenFOAM runs of the paper are measured. Lengths are
in drop radii and times in inertio-capillary times.

The `log` of the run has L and D every 0.05, but its B is the largest radius of the drop. The
two agree while the drop is widest on the plane x = 0. They differ when the drop is thinner
at its middle than near its ends. Both are written, so the difference can be seen:

    <outputDir>/D.csv           t, L, B, D from the stored interfaces
    <outputDir>/Dlog.csv        the log of the run, unchanged, as CSV
    <outputDir>/caseParameters  the parameters of the run
"""
import csv
import glob
import os
import shutil
import sys

import numpy as np


def measure(path):
    """L on the axis, B on the plane x = 0 and the largest radius of one stored interface."""
    pts = np.array([[float(v) for v in line.split()] for line in open(path) if line.strip()])
    x, y = pts[:, 0], pts[:, 1]
    on_axis, on_plane = y.argmin(), x.argmin()
    # The segments end on cell faces, so the first and the last one reach y = 0 and x = 0.
    if y[on_axis] > 1e-9 or x[on_plane] > 1e-9:
        raise SystemExit("%s: the interface does not reach the axis and the plane x = 0" % path)
    return x[on_axis], y[on_plane], y.max()


def main():
    run, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    rows = []
    for path in glob.glob(os.path.join(run, "shape-*")):
        t = float(os.path.basename(path)[len("shape-"):])
        L, B, Bmax = measure(path)
        rows.append((t, L, B, (L - B) / (L + B), Bmax))
    rows.sort()
    with open(os.path.join(out, "D.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["t", "L", "B", "D", "Bmax"])
        for r in rows:
            w.writerow(["%g" % r[0]] + ["%.6f" % v for v in r[1:]])
    with open(os.path.join(run, "log")) as f, open(os.path.join(out, "Dlog.csv"), "w") as g:
        for line in f:
            g.write(",".join(line.lstrip("# ").split()) + "\n")
    shutil.copyfile(os.path.join(run, "parameters"), os.path.join(out, "caseParameters"))
    print("written", os.path.join(out, "D.csv"), "with", len(rows), "interfaces")


if __name__ == "__main__":
    main()

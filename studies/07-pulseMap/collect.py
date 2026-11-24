#!/usr/bin/env python3
"""One line per finished run of the map: inputs, peak deformation and how the run ended.

Usage (in the study folder, on the machine that holds the runs):
    python3 collect.py [results.csv]

Reads runs/*/caseParameters, D.csv and stopReason. Columns:
    run, CaE, Oh, lam, tpIc      inputs
    Dtp                           deformation at the end of the pulse
    Dmax, tmaxIc, LmaxA           peak deformation, its time (t_ic) and the half-length there (radii)
    tendIc                        last time of the record (t_ic)
    stop                          peak, long, or end (ran to its end time)
    inRange                       1 if the drop stayed in the fine mesh (half-length below 1.9 radii)
    peakSeen                      1 if the deformation fell after its largest value, so that the
                                  largest value is the peak
    shed                          1 if liquid of the drop is found away from its surface: the
                                  lengths L or B from the 0.5 crossing differ from the volume-based
                                  Lv or Bv of deformation.py by more than SHED radii at some time.
                                  This happens when the drop sheds liquid (thin jets from pointed
                                  tips, or a sheet at the equator), which the mesh does not resolve.
Python 3.6 and numpy only.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R = 0.1
SHED = 0.02          # in radii, a little less than one cell at 40 cells per radius


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "results.csv")
    runs = os.path.join(HERE, "runs")
    rows = []
    for name in sorted(os.listdir(runs)):
        case = os.path.join(runs, name)
        if not os.path.exists(os.path.join(case, "D.csv")):
            continue
        par = dict(line.split() for line in open(os.path.join(case, "caseParameters"))
                   if len(line.split()) == 2)
        tic, pulse = float(par["tic"]), float(par["pulse"])
        d = np.genfromtxt(os.path.join(case, "D.csv"), delimiter=",", names=True)
        t, D, L = d["t"], d["D"], d["L"]
        i = int(np.argmax(D))
        stop = "end"
        if os.path.exists(os.path.join(case, "stopReason")):
            stop = open(os.path.join(case, "stopReason")).read().split()[0]
        in_range = int(np.nanmax(L) <= 1.9 * R and stop != "long")
        margin = max(0.004, 0.05 * D[i])
        peak_seen = int(t[-1] > pulse and D[-1] < D[i] - margin)
        shed = int(max(np.nanmax(np.abs(d["Lv"] - L)), np.nanmax(np.abs(d["Bv"] - d["B"]))) > SHED * R)
        rows.append([name, par["Ca"], par["Oh"], par["lambda"], "%.5g" % (pulse / tic),
                     "%.5f" % np.interp(pulse, t, D), "%.5f" % D[i], "%.3f" % (t[i] / tic),
                     "%.4f" % (L[i] / R), "%.3f" % (t[-1] / tic), stop, in_range, peak_seen, shed])
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "CaE", "Oh", "lam", "tpIc", "Dtp", "Dmax", "tmaxIc", "LmaxA", "tendIc",
                    "stop", "inRange", "peakSeen", "shed"])
        w.writerows(rows)
    print("%d runs written to %s" % (len(rows), out))


if __name__ == "__main__":
    main()

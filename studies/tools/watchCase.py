#!/usr/bin/env python3
"""Stop a running case once its peak deformation is known.

Usage:
    python3 watchCase.py <caseDir> <solverPID> [poll seconds, default 15]

Started by runCase.sh when WATCH is set. It reads each new time directory and asks the
solver to stop (stopAt writeNow in system/controlDict) in two situations:

  peak    the field is off, at least 0.3 t_ic have passed since the end of the pulse, and the
          deformation has been below its largest value by more than max(0.004, 5% of that
          value) in two written times in a row. The largest value is then the peak.
  long    the half-length L has passed 1.9 radii. The drop is about to leave the uniform
          block of the mesh (2 radii), so its peak deformation is outside the range.

The reason is written to <caseDir>/stopReason. Without a stop the case runs to its endTime.
The script only reads the case and edits its controlDict.
"""
import os
import re
import sys
import time

import numpy as np

from deformation import crossing, read_field, read_internal, time_dirs

R = 0.1
L_STOP = 1.9 * R


def parameters(case):
    out = {}
    for line in open(os.path.join(case, "caseParameters")):
        parts = line.split()
        if len(parts) == 2:
            out[parts[0]] = parts[1]
    return out


def decide(t, L, D, pulse, tic):
    """Reason to stop ("long", "peak") or None, from the records so far (lists)."""
    if L[-1] > L_STOP:
        return "long"
    if pulse is None or t[-1] < pulse + 0.3 * tic or len(D) < 3:
        return None
    peak = max(D)
    margin = max(0.004, 0.05 * peak)
    if D[-1] < peak - margin and D[-2] < peak - margin:
        return "peak"
    return None


def alive(pid):
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    return True


def main():
    case, pid = sys.argv[1], int(sys.argv[2])
    poll = float(sys.argv[3]) if len(sys.argv) > 3 else 15.0
    par = parameters(case)
    tic = float(par["tic"])
    pulse = None if par.get("pulse", "None") == "None" else float(par["pulse"])

    C = read_internal(os.path.join(case, "0", "C"), vector=True)
    x, r = C[:, 0], C[:, 1]
    axis_row = r < 1.01 * r.min()
    mid_cols = np.abs(x) < 1.01 * np.abs(x).min()
    cols = [np.isclose(x, xc) & mid_cols for xc in np.unique(x[mid_cols])]

    done, t, L, D = set(), [], [], []
    while alive(pid):
        for d in time_dirs(case):
            if d in done:
                continue
            try:
                a = read_field(case, d, "alpha.phase1")
                if np.isscalar(a) or len(a) != len(x):
                    raise ValueError("field not complete")
            except (ValueError, OSError):
                break                       # still being written, try again later
            done.add(d)
            Lh = 0.5 * (crossing(x[axis_row], a[axis_row], +1) - crossing(x[axis_row], a[axis_row], -1))
            B = np.mean([crossing(r[c], a[c], +1) for c in cols])
            t.append(float(d))
            L.append(Lh)
            D.append((Lh - B) / (Lh + B))
            reason = decide(t, L, D, pulse, tic)
            if reason:
                path = os.path.join(case, "system", "controlDict")
                txt = open(path).read()
                txt = re.sub(r"^(\s*stopAt\s+)\w+;", r"\1writeNow;", txt, count=1, flags=re.M)
                open(path, "w").write(txt)
                with open(os.path.join(case, "stopReason"), "w") as f:
                    f.write("%s at t/t_ic = %.3f, L/a = %.4f, D = %.4f, largest D = %.4f\n"
                            % (reason, t[-1] / tic, L[-1] / R, D[-1], max(D)))
                print("stop:", reason, "at t/t_ic = %.3f" % (t[-1] / tic))
                return
        time.sleep(poll)


if __name__ == "__main__":
    main()

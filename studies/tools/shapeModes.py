#!/usr/bin/env python3
"""Legendre-mode fit of the drop interface, r(theta) = a0 + sum e_n P_n(cos theta).

Usage: python3 shapeModes.py <caseDir> [time ...]

The 0.5 contour of alpha.phase1 is located along every cell column (radial
crossing) and every cell row (axial crossing) of the uniform block around the
drop, converted to polar coordinates about the origin, and fitted with
P0, P2, P4, P6 on the upper-right quadrant (the drop is symmetric about x = 0
for a uniform field, so odd modes are omitted). D_P2 = 3 e2 / (4 a0) is the
small-deformation deformation carried by P2 alone.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import deformation as dm  # noqa: E402


def contour(x, r, a, half=0.2):
    pts = []
    for xc in np.unique(np.round(x[(np.abs(x) < half) & (r < half)], 9)):
        m = np.isclose(x, xc) & (r < half)
        rr = dm.crossing(r[m], a[m], +1)
        if np.isfinite(rr):
            pts.append((xc, rr))
    for rc in np.unique(np.round(r[r < half], 9)):
        m = np.isclose(r, rc) & (np.abs(x) < half)
        xp = dm.crossing(x[m], a[m], +1)
        if np.isfinite(xp):
            pts.append((xp, rc))
    return np.array(pts)


def fit(pts):
    th = np.arctan2(pts[:, 1], pts[:, 0])
    rad = np.hypot(pts[:, 0], pts[:, 1])
    ok = (th >= 0) & (th <= np.pi / 2)
    mu = np.cos(th[ok])
    P = [np.ones_like(mu), 0.5 * (3 * mu**2 - 1),
         (35 * mu**4 - 30 * mu**2 + 3) / 8,
         (231 * mu**6 - 315 * mu**4 + 105 * mu**2 - 5) / 16]
    A = np.vstack(P).T
    coef, *_ = np.linalg.lstsq(A, rad[ok], rcond=None)
    return coef


def main():
    case = sys.argv[1]
    C = dm.read_internal(os.path.join(case, "0", "C"), vector=True)
    x, r = C[:, 0], C[:, 1]
    times = sys.argv[2:] or dm.time_dirs(case)
    print(f"{'t':>8} {'a0':>9} {'e2':>9} {'e4':>9} {'e6':>9} {'D_P2':>9}")
    for t in times:
        a = dm.read_field(case, t, "alpha.phase1")
        c = fit(contour(x, r, a))
        print(f"{float(t):8.4f} {c[0]:9.5f} {c[1]:9.5f} {c[2]:9.5f} {c[3]:9.5f} {0.75 * c[1] / c[0]:9.5f}")


if __name__ == "__main__":
    main()

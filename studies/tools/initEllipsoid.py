#!/usr/bin/env python3
"""Write alpha.phase1 for a slightly deformed drop r = a0 (1 + eps P2(cos theta)).

Usage: python3 initEllipsoid.py <caseDir> <eps> [a=0.1] [nSub=8]

The volume fraction of each cell is estimated by sub-sampling the cell in the
(x, r) plane with nSub x nSub points, weighted by r (axisymmetric volume).
a0 is chosen so that the drop volume equals that of a sphere of radius a, to
second order in eps (a0 = a (1 - eps^2/5)^(1/3)). The case needs the cell
centres in 0/C and the mesh spacing is taken from the uniform inner block.
The field is written in ASCII with exact zeros outside the drop.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import deformation as dm  # noqa: E402


def main():
    case, eps = sys.argv[1], float(sys.argv[2])
    a = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
    nsub = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    a0 = a * (1 - eps**2 / 5) ** (1 / 3)

    C = dm.read_internal(os.path.join(case, "0", "C"), vector=True)
    x, r = C[:, 0], C[:, 1]
    dx = 2 * np.abs(x).min()
    dr = 2 * r.min()

    alpha = np.zeros(len(x))
    near = np.hypot(x, r) < 1.5 * a
    s = (np.arange(nsub) + 0.5) / nsub - 0.5
    sx, sr = np.meshgrid(s * dx, s * dr, indexing="ij")
    for i in np.where(near)[0]:
        px = x[i] + sx
        pr = np.abs(r[i] + sr)
        rho = np.hypot(px, pr)
        mu = np.where(rho > 0, px / np.where(rho > 0, rho, 1), 1.0)
        rs = a0 * (1 + eps * 0.5 * (3 * mu**2 - 1))
        inside = rho < rs
        alpha[i] = np.sum(inside * pr) / np.sum(pr)

    path = os.path.join(case, "0", "alpha.phase1")
    with open(path) as f:
        txt = f.read()
    start = txt.index("internalField")
    end = txt.index(";", start)
    body = "internalField   nonuniform List<scalar>\n%d\n(\n%s\n)\n" % (
        len(alpha),
        "\n".join("%.12g" % v for v in alpha),
    )
    txt = txt[:start] + body + txt[end:]
    txt = txt.replace("format      binary;", "format      ascii;")
    with open(path, "w") as f:
        f.write(txt)
    D0 = (3 * eps / 2) / (2 + eps / 2)
    print(f"wrote {path}: eps={eps} a0={a0:.6f} D0~{D0:.4f} volume fraction sum={alpha.sum():.3f}")


if __name__ == "__main__":
    main()

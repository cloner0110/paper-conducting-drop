#!/usr/bin/env python3
"""Drop deformation D(t), net charge and volume error from a case.

Usage:
    python3 deformation.py <caseDir> [output.csv]

Fields may be ASCII or binary, reconstructed or in processor* directories.
The cell centres and volumes must be in <caseDir>/0 (reconstructed),
written with
    postProcess -funcs '(writeCellCentres writeCellVolumes)' -time 0

Geometry assumed: axisymmetric wedge, x is the axis (field direction), y is
the radial direction, drop centred at x = 0.

L is the half-length along the axis and B the equatorial radius, both taken
where alpha.phase1 crosses 0.5 (linear interpolation between cell centres):
L on the first cell row next to the axis, B on the two cell columns either
side of x = 0 (averaged). D = (L - B)/(L + B), positive for a prolate drop.

netQ is the total free charge divided by the total absolute charge, and
dVol is the relative change of the drop volume sum(alpha*V).

Lv, Bv and Dv are the same quantities from the volume of drop liquid in the
cell row on the axis and in the two cell columns at the equator: Lv is half
of the length of liquid along the axis row, and Bv is the radius of the disc
with the volume of liquid found in a column. They do not depend on where the
interface sits inside a cell, which the 0.5 crossing does by up to about a
tenth of a cell.
"""
import csv
import os
import re
import sys

import numpy as np


def _is_binary(raw):
    m = re.search(rb"format\s+(\w+)\s*;", raw[:2000])
    return m is not None and m.group(1) == b"binary"


def read_internal(path, vector=False):
    """internalField of a volScalarField/volVectorField, ASCII or binary.

    Python parses subnormal numbers (e.g. 5.9e-311) that OpenFOAM's own
    ASCII reader rejects, so ASCII results stay readable here.
    """
    with open(path, "rb") as f:
        raw = f.read()
    ncomp = 3 if vector else 1
    m = re.search(rb"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", raw)
    if m:
        n = int(m.group(1))
        if _is_binary(raw):
            data = np.frombuffer(raw, dtype="<f8", count=n * ncomp, offset=m.end())
            return data.reshape(n, 3) if vector else data.copy()
        body = raw[m.end():].decode("latin-1")
        if vector:
            vals = re.findall(r"\(([^()]*)\)", body)[:n]
            return np.array([[float(v) for v in s.split()] for s in vals])
        end = body.index(")")
        return np.array(body[:end].split(), dtype=float)[:n]
    m = re.search(rb"internalField\s+uniform\s+([^;]+);", raw)
    if m is None:
        raise ValueError(f"cannot read internalField from {path}")
    return float(m.group(1).decode().strip("() ").split()[0])


def read_labels(path):
    """A labelIOList such as cellProcAddressing (32-bit labels)."""
    with open(path, "rb") as f:
        raw = f.read()
    body_start = raw.index(b"}", raw.index(b"FoamFile")) + 1
    m = re.search(rb"(\d+)\s*\(", raw[body_start:])
    n = int(m.group(1))
    start = body_start + m.end()
    if _is_binary(raw):
        return np.frombuffer(raw, dtype="<i4", count=n, offset=start).astype(int)
    end = raw.index(b")", start)
    return np.array(raw[start:end].split(), dtype=int)


def read_field(case, time, name, vector=False):
    """Field from the case, or assembled from processor* directories."""
    path = os.path.join(case, time, name)
    if os.path.exists(path):
        return read_internal(path, vector)
    procs = sorted(
        (d for d in os.listdir(case) if re.fullmatch(r"processor\d+", d)),
        key=lambda d: int(d[9:]),
    )
    parts, addr = [], []
    for p in procs:
        parts.append(read_internal(os.path.join(case, p, time, name), vector))
        addr.append(read_labels(os.path.join(case, p, "constant", "polyMesh", "cellProcAddressing")))
    n = sum(len(a) for a in addr)
    out = np.zeros((n, 3)) if vector else np.zeros(n)
    for vals, a in zip(parts, addr):
        out[a] = vals
    return out


def crossing(s, a, side):
    """Outermost position along s where a crosses 0.5 (side=+1 or -1)."""
    order = np.argsort(s)
    s, a = s[order], a[order]
    idx = np.where((a[:-1] - 0.5) * (a[1:] - 0.5) <= 0)[0]
    idx = idx[a[idx] != a[idx + 1]]
    if len(idx) == 0:
        return np.nan
    i = idx[-1] if side > 0 else idx[0]
    return s[i] + (0.5 - a[i]) * (s[i + 1] - s[i]) / (a[i + 1] - a[i])


def time_dirs(case):
    """Times with alpha.phase1 in the case or in processor0."""
    out = set()
    for base in (case, os.path.join(case, "processor0")):
        if not os.path.isdir(base):
            continue
        for d in os.listdir(base):
            try:
                float(d)
            except ValueError:
                continue
            if os.path.exists(os.path.join(base, d, "alpha.phase1")):
                out.add(d)
    return sorted(out, key=float)


def main():
    case = sys.argv[1]
    out_csv = sys.argv[2] if len(sys.argv) > 2 else None

    C = read_internal(os.path.join(case, "0", "C"), vector=True)
    V = read_internal(os.path.join(case, "0", "V"))
    x, r = C[:, 0], C[:, 1]

    axis_row = r < 1.01 * r.min()
    mid_cols = np.abs(x) < 1.01 * np.abs(x).min()
    cols = [np.isclose(x, xc) & mid_cols for xc in np.unique(x[mid_cols])]

    # Volume-based lengths: cross-section of the axis row and wedge factor of the mesh,
    # both from the cell next to the axis and to the plane x = 0 (uniform block).
    h = 2.0 * np.abs(x).min()
    first = int(np.argmin(np.abs(x) + r))
    row_area = V[first] / h                 # cross-section of the cell row on the axis
    wedge = V[first] / h**3                 # V = wedge * dx * (r_out^2 - r_in^2)

    rows = []
    vol0 = None
    for t in time_dirs(case):
        a = read_field(case, t, "alpha.phase1")
        if np.isscalar(a):
            continue
        xp = crossing(x[axis_row], a[axis_row], +1)
        xm = crossing(x[axis_row], a[axis_row], -1)
        L = 0.5 * (xp - xm)
        B = np.mean([crossing(r[c], a[c], +1) for c in cols])
        D = (L - B) / (L + B)
        Lv = 0.5 * float(np.sum(a[axis_row] * V[axis_row])) / row_area
        Bv = float(np.mean([np.sqrt(np.sum(a[c] * V[c]) / (wedge * h)) for c in cols]))
        Dv = (Lv - Bv) / (Lv + Bv)
        vol = float(np.sum(a * V))
        vol0 = vol if vol0 is None else vol0
        netq = np.nan
        try:
            q = read_field(case, t, "rhoE")
        except (FileNotFoundError, ValueError):
            q = None
        if q is not None and not np.isscalar(q) and np.sum(np.abs(q) * V) > 0:
            netq = float(np.sum(q * V) / np.sum(np.abs(q) * V))
        rows.append((float(t), L, B, D, netq, vol / vol0 - 1, Lv, Bv, Dv))

    header = ("t", "L", "B", "D", "netQ", "dVol", "Lv", "Bv", "Dv")
    if out_csv:
        with open(out_csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(rows)
    print("{:>8} {:>9} {:>9} {:>9} {:>11} {:>10} {:>9} {:>9} {:>9}".format(*header))
    for row in rows:
        print("{:8.4f} {:9.5f} {:9.5f} {:9.5f} {:11.2e} {:10.2e} {:9.5f} {:9.5f} {:9.5f}".format(*row))


if __name__ == "__main__":
    main()

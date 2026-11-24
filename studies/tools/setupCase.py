#!/usr/bin/env python3
"""Create a drop case from the tutorial with given parameters.

Usage (OpenFOAM environment loaded):
    python3 setupCase.py <caseDir> [--Ca 0.3] [--sgmD 250] [--sgmC 100]
        [--epsD 2] [--epsC 1] [--cpr 40] [--endTime 1.2] [--writeInterval 0.05]
        [--np 3] [--pulse T]

All quantities are in the tutorial's consistent units (R = 0.1, gamma = 1,
rho = 1, nu = 1, electrode gap 2 unless --outer is given). The field strength follows from
Ca_E = epsC E^2 R / gamma. --pulse switches the field off at t = T with a
step in the floor potential.

Mesh: the inner block (0.4 x 0.2 around the drop) has uniform spacing
R/cpr. The outer blocks span 0.8 with a geometric grading whose first cell
matches the inner spacing; the number of outer cells is chosen so that the
cell-to-cell growth stays at or below 1.1.
"""
import argparse
import math
import os
import shutil
import re

R = 0.1
GAMMA = 1.0
RHO = 1.0
TIC = (RHO * R**3 / GAMMA) ** 0.5      # inertio-capillary time, 0.0316
# Base case: "caseTemplate" in the repository of the paper, "Tutorial/dielectricDroplet" in the
# repository of the solver.
_ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
_BASES = (os.path.join(_ROOT, "caseTemplate"), os.path.join(_ROOT, "Tutorial", "dielectricDroplet"))
TUTORIAL = next((p for p in _BASES if os.path.isdir(p)), _BASES[-1])


def _edit(case, path, func):
    full = os.path.join(case, path)
    with open(full) as f:
        txt = f.read()
    new = func(txt)
    with open(full, "w") as f:
        f.write(new)


def foam_set(case, path, entry, value):
    """Set a dictionary entry by editing the text in place.

    foamDictionary -set rewrites the whole file, which expands $variables
    into fixed numbers and rounds every number to six digits, so it is not
    used here. entry is either a top-level keyword ("endTime"), a keyword
    inside a named block ("phase1.sgm"), or a whole named block to replace
    ("boundaryField.floor", value given as "{ ... }").
    """

    def top_level(txt, key, val):
        pat = re.compile(rf"^(\s*{re.escape(key)}\s+)[^;\n]*;", re.M)
        if not pat.search(txt):
            raise KeyError(f"{key} not found in {path}")
        return pat.sub(lambda m: f"{m.group(1)}{val};", txt, count=1)

    def block_span(txt, name):
        m = re.search(rf"(^|\s){re.escape(name)}\s*\{{", txt)
        if m is None:
            raise KeyError(f"block {name} not found in {path}")
        start = m.start() + len(m.group(1))
        depth, i = 0, txt.index("{", m.start())
        while True:
            if txt[i] == "{":
                depth += 1
            elif txt[i] == "}":
                depth -= 1
                if depth == 0:
                    return start, i + 1
            i += 1

    def edit(txt):
        parts = entry.split(".")
        if len(parts) == 1:
            return top_level(txt, parts[0], value)
        if parts[0] == "boundaryField":
            parts = parts[1:]
        if len(parts) == 1:
            s, e = block_span(txt, parts[0])
            return txt[:s] + f"{parts[0]}\n    {value}" + txt[e:]
        s, e = block_span(txt, parts[0])
        inner = top_level(txt[s:e], parts[1], value)
        return txt[:s] + inner + txt[e:]

    _edit(case, path, edit)


def growth_ratio(first, length, n):
    """Ratio r with first*(r^n - 1)/(r - 1) = length (bisection)."""
    lo, hi = 1.0 + 1e-12, 2.0
    for _ in range(200):
        r = 0.5 * (lo + hi)
        total = first * (r**n - 1) / (r - 1)
        if total > length:
            hi = r
        else:
            lo = r
    return 0.5 * (lo + hi)


def outer_cells(first, length, max_ratio=1.1):
    n = 4
    while growth_ratio(first, length, n) > max_ratio:
        n += 1
    return n, growth_ratio(first, length, n)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("case")
    p.add_argument("--Ca", type=float, default=0.3)
    p.add_argument("--sgmD", type=float, default=250.0)
    p.add_argument("--sgmC", type=float, default=100.0)
    p.add_argument("--epsD", type=float, default=2.0)
    p.add_argument("--epsC", type=float, default=1.0)
    p.add_argument("--cpr", type=int, default=40)
    p.add_argument("--endTime", type=float, default=1.2)
    p.add_argument("--writeInterval", type=float, default=0.05)
    p.add_argument("--np", type=int, default=3)
    p.add_argument("--pulse", type=float, default=None)
    p.add_argument("--smoothing", type=int, default=0,
                   help="nCurvatureSmoothing passes (0 = interFoam force)")
    p.add_argument("--capFactor", type=float, default=0.5,
                   help="capillaryDeltaTFactor")
    p.add_argument("--curvature", default=None,
                   help="curvatureModel: gradAlpha, smoothed, RDF or levelSet")
    p.add_argument("--Oh", type=float, default=None,
                   help="Ohnesorge number mu_c/sqrt(rho gamma R); sets the viscosities "
                        "(default: tutorial values, nu = 1 in both phases, Oh = 3.16)")
    p.add_argument("--lam", type=float, default=1.0,
                   help="viscosity ratio mu_d/mu_c, used with --Oh")
    p.add_argument("--tpIc", type=float, default=None,
                   help="pulse length in units of the inertio-capillary time (sets --pulse)")
    p.add_argument("--tendIc", type=float, default=None,
                   help="end time in units of the inertio-capillary time (sets --endTime)")
    p.add_argument("--writeIc", type=float, default=None,
                   help="write interval in units of the inertio-capillary time")
    p.add_argument("--outer", type=float, default=10.0,
                   help="distance of the electrodes and of the outer radial boundary from the "
                        "drop centre, in drop radii (tutorial mesh: 10)")
    p.add_argument("--levelSet", default="",
                   help="extra entries of the levelSet sub-dictionary, for example "
                        "'nRedistanceIter 30; widthCoeff 2;' (curvature levelSet only)")
    a = p.parse_args()

    if a.tpIc is not None:
        a.pulse = a.tpIc * TIC
    if a.tendIc is not None:
        a.endTime = a.tendIc * TIC
    if a.writeIc is not None:
        a.writeInterval = a.writeIc * TIC

    case = os.path.abspath(a.case)
    if os.path.exists(case):
        shutil.rmtree(case)
    shutil.copytree(TUTORIAL, case)
    for f in ("Allrun", "Allclean"):
        if os.path.exists(os.path.join(case, f)):
            os.remove(os.path.join(case, f))

    # Mesh
    dx = R / a.cpr
    half = a.outer * R                      # electrodes at x = -half and x = half
    n_out, ratio = outer_cells(dx, half - 0.2)
    grading = ratio ** (n_out - 1)
    bm = "system/blockMeshDict"
    foam_set(case, bm, "nAxIn", int(round(0.4 / dx)))
    foam_set(case, bm, "nRIn", int(round(0.2 / dx)))
    foam_set(case, bm, "nAx", n_out)
    foam_set(case, bm, "nROut", n_out)
    foam_set(case, bm, "g", f"{grading:.6g}")
    foam_set(case, bm, "gInv", f"{1.0 / grading:.6g}")
    if a.outer != 10.0:
        z_out = half * math.tan(math.radians(1.0))
        foam_set(case, bm, "x0", f"{-half:.9g}")
        foam_set(case, bm, "x3", f"{half:.9g}")
        foam_set(case, bm, "zOut", f"{z_out:.9g}")
        foam_set(case, bm, "zOutNeg", f"{-z_out:.9g}")
        # outer radius of the vertices 12 to 19, written as 1 in the tutorial
        _edit(case, bm, lambda t: re.sub(r"\((\$x[0-3]) 1 (\$zOut(?:Neg)?)\)",
                                         lambda m: f"({m.group(1)} {half:.9g} {m.group(2)})", t))

    # Run control
    cd = "system/controlDict"
    foam_set(case, cd, "endTime", a.endTime)
    foam_set(case, cd, "writeInterval", a.writeInterval)
    foam_set(case, cd, "writeFormat", "binary")
    foam_set(case, cd, "capillaryDeltaTFactor", a.capFactor)
    foam_set(case, "system/decomposeParDict", "numberOfSubdomains", a.np)

    # Curvature model (keywords added to transportProperties)
    with open(os.path.join(case, "constant/transportProperties"), "a") as f:
        f.write(f"\n// Passes of curvature smoothing, 0 = interFoam force\n"
                f"nCurvatureSmoothing {a.smoothing};\n")
        if a.curvature:
            f.write(f"curvatureModel {a.curvature};\n")
        if a.curvature == "levelSet":
            # only the curvature comes from the level set in this solver
            f.write("\nlevelSet\n{\n    propertiesFrom  volumeFraction;\n"
                    f"    {a.levelSet}\n}}\n")

    # Viscosities from the Ohnesorge number and the viscosity ratio
    if a.Oh is not None:
        nu_c = a.Oh * (GAMMA * R / RHO) ** 0.5
        tp_ = "constant/transportProperties"
        foam_set(case, tp_, "phase1.nu", f"nu [0 2 -1 0 0 0 0] {a.lam * nu_c!r}")
        foam_set(case, tp_, "phase2.nu", f"nu [0 2 -1 0 0 0 0] {nu_c!r}")

    # Electrical properties
    ep = "constant/electricalProperties"
    foam_set(case, ep, "phase1.sgm", f"sgm [-1 -3 3 0 0 2 0] {a.sgmD}")
    foam_set(case, ep, "phase2.sgm", f"sgm [-1 -3 3 0 0 2 0] {a.sgmC}")
    foam_set(case, ep, "phase1.eps", f"eps [-1 -3 4 0 0 2 0] {a.epsD}")
    foam_set(case, ep, "phase2.eps", f"eps [-1 -3 4 0 0 2 0] {a.epsC}")

    # Field strength and electrode potential
    E = (a.Ca * GAMMA / (a.epsC * R)) ** 0.5
    V = E * 2.0 * half
    shutil.copytree(os.path.join(case, "0.orig"), os.path.join(case, "0"))
    ue = "0/Ue"
    if a.pulse is None:
        foam_set(case, ue, "boundaryField.floor.value", f"uniform {V!r}")
    else:
        eps_t = 1e-9
        table = f"table ((0 {V!r}) ({a.pulse!r} {V!r}) ({a.pulse + eps_t!r} 0) (1e6 0))"
        foam_set(
            case,
            ue,
            "boundaryField.floor",
            f"{{ type uniformFixedValue; uniformValue {table}; value uniform {V!r}; }}",
        )

    with open(os.path.join(case, "caseParameters"), "w") as f:
        f.write(
            f"Ca {a.Ca}\nE {E!r}\nV {V!r}\nsgmD {a.sgmD}\nsgmC {a.sgmC}\n"
            f"epsD {a.epsD}\nepsC {a.epsC}\ncpr {a.cpr}\nnOuter {n_out}\n"
            f"outerGrowth {ratio:.4f}\nouter {a.outer}\npulse {a.pulse}\n"
            f"smoothing {a.smoothing}\ncapFactor {a.capFactor}\ncurvature {a.curvature}\n"
            f"Oh {a.Oh}\nlambda {a.lam}\ntic {TIC!r}\nendTime {a.endTime!r}\n"
        )
    print(f"{case}: Ca={a.Ca} E={E:.5g} V={V:.5g} cpr={a.cpr} nOuter={n_out} growth={ratio:.4f}")


if __name__ == "__main__":
    main()

# Study 00: hydrodynamic checks with no electric field

## Purpose

An earlier test with a field (not kept in this repository) showed the forced deformation
developing about 2.6 times more slowly than the transient theory, while the electrostatics
matched theory. This study removes the field and tests the two-phase flow alone. A drop released from a slightly prolate shape
r = a0 (1 + 0.067 P2(cos theta)), so D0 = 0.049, should relax to a sphere as
D(t) = D0 exp(-t/tau), with tau = (mu a/gamma)(2 lambda + 3)(19 lambda + 16)/(40 (lambda + 1))
= 0.219 for lambda = 1, a = 0.1, mu = gamma = 1. A drop at rest should stay spherical.

All runs were made on smartsimet with OpenFOAM v2312 (2026-11-16 and 17).

## Scripts

- `Allrun` static drops (curvature smoothing 0 and 2) and relaxation runs (time-step factor 0.5
  and 0.25, smoothing 2).
- `Allrun.relaxSweep` relaxation at 20, 40 and 80 cells per radius with smoothing 0, 2 and 4.
- `Allrun.rdf` relaxation and static drop with the RDF curvature model.
- `../tools/fitRelaxation.py` fits D(t) = D_eq + (D0 - D_eq) exp(-t/tau), and also with D_eq = 0.

## Results

### Stock interFoam curvature (curvatureModel gradAlpha)

| Run | Cells per radius | tau (free fit) | D_eq | tau with D_eq = 0 |
|---|---|---|---|---|
| relax, time-step factor 0.5 | 40 | 0.33 (1.5 x theory) | 0.034 | 1.63 (7.5 x) |
| relax, time-step factor 0.25 | 40 | 0.33 | 0.034 | 1.63 |
| relax, stock interFoam (t = 0.1) | 40 | 0.26 | 0.035 | 1.06 |
| relax | 20 | 1.21 | 0.025 | 2.70 (12 x) |

The drop does not relax to a sphere. It stops at D_eq of about 0.03 when started from 0.049,
while a drop started as a sphere stops at D of about 0.002. The final shape therefore depends on
the starting shape, which behaves like friction rather than a single wrong equilibrium. The
result does not depend on the time step. Stock interFoam gives the same result, so this is a
property of the CSF curvature on this axisymmetric mesh and not of the changes to the solver.

The cause is the curvature itself. On the static drop at t = 0.2, interFoam's curvature field has
the right mean (19.5 against 20) but a cell-to-cell scatter of 26, and next to the axis it is
35 to 40. A P2 shape changes the curvature by only about 13%, so at 40 cells per radius the
driving force of the relaxation is smaller than the curvature noise.

### Smoothed curvature (curvatureModel smoothed)

| Run | Cells per radius | tau (free fit) | D_eq | tau with D_eq = 0 |
|---|---|---|---|---|
| 2 passes | 40 | 0.35 | 0.019 | 0.72 (3.3 x) |
| 2 passes | 20 | 0.40 | 0.031 | 1.33 |
| 4 passes | 20 | 0.54 | 0.014 | 0.81 (3.7 x) |

Smoothing halves the false equilibrium but does not remove it. A static drop with 2 passes
deforms more than without smoothing (D of 0.007 at t = 0.2 against 0.002).

### RDF curvature (curvatureModel RDF, plicRDF reconstruction from v2312 geometricVoF)

At 20 cells per radius the relaxation follows the theory closely (D = 0.0433, 0.0283 and 0.0196
at t = 0.02, 0.1 and 0.2, against 0.0433, 0.0300 and 0.0190; tau with D_eq = 0 is 0.214, or
0.98 x theory). The static drop is not stable, however. At 20 cells per radius it drifts prolate
(D = 0.017 at t = 0.1 and still growing). At 40 cells per radius it drifts oblate and levels off
at about -0.011, and the relaxation run grows from 0.049 to about 0.062 instead of decaying.
Halving the time step, using isoAlpha instead of plicRDF, and excluding cells with alpha below
1e-3 from the reconstruction did not change this.

## Conclusion

Neither the stock curvature nor the two alternatives tried here gives the capillary dynamics of a
slightly deformed axisymmetric drop at 20 to 40 cells per radius. Pulse-limited breakup depends
directly on these dynamics, so the curvature has to be fixed before the map is computed.
The curvature from a level set of study 04 (`../04-levelSetCurvature`) is the fix that was adopted.

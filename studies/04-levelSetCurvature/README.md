# Study 04: level-set curvature, no electric field

Tests of `curvatureModel levelSet` in interDielectricFoam with the two cases that the curvature of
interFoam failed in study 00: a drop at rest, and the relaxation of a slightly prolate drop
(D0 = 0.049, lambda = 1, Oh = 3.16, theory tau = 0.21875 in case units).

| Script | Runs |
|---|---|
| `Allrun [tag] [entries]` | `static_cpr20`, `static_cpr40`, `relax_cpr20`, `relax_cpr40` (15 re-distancing steps by default) |
| `Allrun.sensitivity` | `sens_w1` (width 1.0 h), `sens_n40` (40 steps), `sens_dAlpha`, `sens_dAlpha_n40` (delta from alpha), all at 20 cells per radius |
| `Allrun.redistance` | `relax_cpr20_n80`, `relax_cpr20_n40_long`, `static_cpr20_n40`, then `relax_cpr40_n40`, `static_cpr40_n40` |

Result (fit of D0 exp(-t/tau) with `../tools/fitRelaxation.py`, column tau0/th):

| Case | tau / theory | Note |
|---|---|---|
| interFoam curvature, 40 cells (study 00) | no relaxation | D stalls near 0.034 to 0.038 |
| level set, 15 steps, 20 cells | 1.30 | |
| level set, 15 steps, 40 cells | 1.41 | `relax_cpr40_rerun`, record to t = 0.40 (1.33 from the first run, stopped at t = 0.22) |
| level set, 40 steps, 20 cells | 0.98 | |
| level set, 40 steps, 40 cells | 1.02 | `relax_cpr40_n40_rerun`, record to t = 0.40 (1.02 also from the first run, stopped at t = 0.30) |

**Use `nRedistanceIter 40`.** With 15 steps the relaxation is 30% too slow and the error does not
fall with the mesh.

The first runs at 40 cells per radius were stopped early to free the machine, and their data are
in `D_partial.csv`. The two relaxation cases were rerun to t = 0.40 on 2026-11-24 (one core each,
in the queue of `../07-pulseMap/jobs_round2.txt`), and the paper uses the reruns. Data on smartsimet:
`/media/raidStorage/cloner0110/pulseDeformationPaper/01-verification/04-levelSetCurvature`.

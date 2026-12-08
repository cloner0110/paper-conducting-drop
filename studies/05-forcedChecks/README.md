# Study 05: response to a field with the level-set curvature (gate for the paper)

Three runs with a conducting drop (sgmD 1e6, sgmC 100), `curvatureModel levelSet` and 40
re-distancing steps. They decide whether the solver can be used for the pulse map.

| Run | Case | Reference |
|---|---|---|
| `pulseA` | Ca_E 0.4, Oh 0.1, lambda 0.1, pulse 1.25 t_ic, 40 cells per radius | smooth D(t) that returns towards zero |
| `pulseB` | Ca_E 0.4, Oh 1, lambda 0.1, pulse 3 t_ic, 40 cells per radius | smooth D(t) that returns towards zero |
| `step` | Ca_E 0.1, Oh 3.16, lambda 1, field on to 20 t_ic, 30 cells per radius | Taylor (1964) spheroid model D = 0.0694; Eq. of Esmaeeli and Sharifi (2011) for the time constant |

`Allrun` starts the jobs of `jobs.txt` through `../tools/pool.sh`, which leaves one core of the
machine free and runs one job at a time while other users fill the machine.

Data on smartsimet:
`/media/raidStorage/cloner0110/pulseDeformationPaper/01-verification/05-forcedChecks`.

Cross-check with a second code: earlier Basilisk runs of the same cases gave D(t_p) = 0.38 and
D_max about 0.46 at t about 1.8 t_ic for `pulseA`, D(t_p) = 0.34 and a peak of about 0.35 for
`pulseB`, and a steady D of 0.0688 with a time constant of 1.28 times the creeping-flow value
for `step`. The comparison used in the paper is in `../08-basiliskCheck`.

## Results (2026-11-20)

| Run | Time on one core | D at the end of the pulse | Peak D | D at the end of the run |
|---|---|---|---|---|
| `pulseA` | 43 min | 0.374 | 0.445 at 1.80 t_ic | 0.046 at 3.2 t_ic |
| `pulseB` | 73 min | 0.340 | 0.347 at 3.15 t_ic | 0.115 at 5.5 t_ic |
| `step` | 93 min | | 0.060 at 20 t_ic, still rising | |

The volume of the drop is conserved to 1e-13 in all three runs. Both pulses give a smooth D(t) that
returns towards zero, so the gate is passed. A fit of Dss (1 - exp(-t/tau_f)) to the step run gives
Dss = 0.067 and tau_f = 1.30 tau; the record is too short for the steady value, and the run is
continued to 40 t_ic in study 06. `shapes.npz` in `pulseA` and `pulseB` holds the volume fraction at
four times (`../tools/exportShapes.py`), used for Figure 3 of the manuscript.

## Views of the drop (2026-11-24)

`../tools/renderDrop.py` renders the drop with ParaView 6 on smartsimet (`pvbatch6`): the 0.5
contour of the volume fraction in the meridian plane is swept about the axis and coloured by
the free charge density `rhoE`. Six views of `pulseA` (0.05, 0.6, 1.25, 1.8, 2.5, 3.2 t_ic) and of
`pulseB` (0.05, 1, 2, 3, 4.25, 5.5 t_ic) are in `runs/<run>/snapshots` on smartsimet and in
`manuscript/figures/snapshots` on the laptop, with the same colour range (1300 in case units)
and the same scale. Their outlines give panels (c) and (d) of the figure of the response to one
pulse. Since 2026-12-08 `plotPulseResponse.py` shades these outlines in one colour, and the
charge is no longer shown in the figure.

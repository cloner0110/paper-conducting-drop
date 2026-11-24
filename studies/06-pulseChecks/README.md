# Study 06: checks of the peak deformation before the map

Pulse A of study 05 (Ca_E 0.4, Oh 0.1, lambda 0.1, pulse 1.25 t_ic) is repeated with one change
at a time. Level-set curvature with 40 re-distancing steps in all runs.

| Run | Change | Purpose |
|---|---|---|
| `pulseA_cpr20` | 20 cells per radius | mesh check of D_max (40 cells is `05-forcedChecks/runs/pulseA`) |
| `pulseA_cpr30` | 30 cells per radius | mesh check of D_max, and the resolution of the map |
| `pulseA_cpr30_K1e3` | conductivity ratio 1e3, 30 cells | the drop behaves as a conductor at the ratio 1e4 |
| step, continued | `05-forcedChecks/runs/step` from 20 to 40 t_ic | steady deformation against Taylor (1964) |

`Allrun` starts the jobs through `../tools/pool.sh` with `MINJOBS=0`. A run then starts only when
one core of the machine stays free, so the study waits while other work fills the machine.

## Results of the first set (2026-11-21)

| Run | D at the end of the pulse | Peak D | Time of the peak | Time on one core |
|---|---|---|---|---|
| `pulseA_cpr20` | 0.360 | 0.427 | 1.75 t_ic | 4 min |
| `pulseA_cpr30` | 0.368 | 0.440 | 1.85 t_ic | 16 min |
| `05-forcedChecks/runs/pulseA` (40 cells) | 0.374 | 0.445 | 1.80 t_ic | 43 min |
| `pulseA_cpr30_K1e3` | 0.366 | 0.435 | 1.90 t_ic | 16 min |

The step run reached D = 0.0652 at 40 t_ic and was still rising slowly (Taylor's model: 0.0694).

## Second set (`Allrun.more`, `jobsMore.txt`, done 2026-11-22)

| Run | Change | Purpose |
|---|---|---|
| `pulseA_cpr30_K1e5` | conductivity ratio 1e5, 30 cells | how far the ratio 1e4 is from the conducting limit |
| `pulseA_cpr30_far20` | electrodes and outer boundary at 20 radii (`--outer 20`), 30 cells | effect of the electrode distance |
| `steady_cpr20`, `steady_cpr30`, `steady_cpr40` | Ca_E 0.1, Oh 0.5, lambda 1, field kept on to 12 t_ic | steady deformation against Taylor (1964), 0.0694, at three cell sizes |

The pool now pauses running solvers (SIGSTOP) when other work fills the machine and resumes them
when a core is free again.

Data on smartsimet:
`/media/raidStorage/cloner0110/pulseDeformationPaper/01-verification/06-pulseChecks`.

Results of the second set:

| Run | Result |
|---|---|
| `pulseA_cpr30_K1e5` | peak D 0.441 (0.440 with the ratio 1e4, 0.435 with 1e3) |
| `pulseA_cpr30_far20` | peak D 0.439 (0.440 with the electrodes at 10 radii) |
| `steady_cpr20`, `steady_cpr30`, `steady_cpr40` | D at 12 t_ic: 0.0694, 0.0656, 0.0689. Taylor (1964): 0.0694 |

The low steady value at 30 cells is in the solution, not in the measurement: the volume-based
columns `Lv`, `Bv`, `Dv` of `../tools/deformation.py` give 0.0688, 0.0663, 0.0684 (`Dv.csv`).
The map is run at 40 cells per radius.

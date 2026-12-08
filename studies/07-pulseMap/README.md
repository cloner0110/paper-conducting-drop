# Study 07: map of the peak deformation under one pulse

Runs for the regression of the paper. Each run is one pulse (Ca_E, Oh, lambda, t_p/t_ic) on a
conducting drop (conductivity ratio 1e4), with the level-set curvature (40 re-distancing steps)
and 40 cells per radius.

| File | Content |
|---|---|
| `design.py` | First set: 40 points of a Latin hypercube in (Ca_E, log Oh, log lambda, log t_p/t_ic). Writes `batches/batch00.csv` and `jobs_batch00.txt`. Run on the laptop. |
| `Allrun <batch>` | Runs `jobs_<batch>.txt` through `../tools/pool.sh` with `WATCH=1`. |
| `surrogate.py` | Gaussian-process regression of the peak deformation: fit to the runs with a known peak, leave-one-out test, error on the test runs, choice of the next runs (`--next 15 --batch batch02`) and of new test runs (`--testNext 15 --batch test01`). Writes `leaveOneOut.csv`, `testPredictions.csv` and `model.json`. Run on the laptop. |
| `collect.py` | One line per finished run (inputs, D at the end of the pulse, peak D, how the run ended, and the flag `shed`) into `results.csv`. |
| `paperNumbers.py` | Prints the numbers quoted in Sections 5.2 and 5.3 of the manuscript into `paperNumbers.txt`. |
| `limitModels.txt` | Numbers of Section 6.2 (runs against two linear models), printed by `manuscript/figures/scripts/plotLimits.py`. |
| `dropSize.txt` | Numbers of Section 6.3 (drops of different sizes in the same liquids and field), printed by `manuscript/figures/scripts/plotDropSize.py`. |

Ranges: Ca_E 0.05 to 0.5, Oh 0.05 to 3, lambda 0.01 to 1, t_p/t_ic 0.1 to 10.

A run lasts t_p + 3 t_ic at most. `../tools/watchCase.py` stops it earlier in two cases:
`peak` (the deformation has fallen below its largest value after the pulse) and `long` (the
half-length passed 1.9 radii, so the drop is leaving the fine mesh and the pulse is outside the
range of the map). The reason is in `runs/<run>/stopReason`.

| Batch | Runs | Status |
|---|---|---|
| `batch00` | m000 to m039, Latin hypercube, seed 20261123 | done 2026-11-23: 33 in the range, 7 left it |
| `test00` | t000 to t014, random points, seed 20261124, never used for the fit | done 2026-11-23: 13 with a known peak, 2 left the range |
| `batch01` | m040 to m054, placed where the first model was least sure of D_max | done 2026-11-23: 10 with a known peak, 5 left the range |
| `batch02` | m055 to m069, largest std(D)/D of the 43-run model, five runs in each band of the predicted peak (0.08 to 0.15, 0.15 to 0.25, 0.25 to 0.35) | done 2026-11-24: 12 with a known peak, 1 left the range (m057), 2 set aside (m060, m069) |
| `test01` | t015 to t029, random pulses with a predicted peak between 0.1 and 0.40 (43-run model), seed 20261125, never used for the fit | done 2026-11-24: all 15 with a known peak |

Data on smartsimet: `/media/raidStorage/cloner0110/pulseDeformationPaper/02-pulseMap`.

## Runs that left the range (2026-11-23)

A run that left the range has no known peak. Until 2026-11-23 such runs entered the fit with
D = 0.45 at their nominal pulse length. The first six runs of `batch01` (five of them left the
range) then made the error on `test00` worse (rms 0.019 against 0.005 with the 40 runs of
`batch00`). The fit now uses only the runs with a known peak. The runs that left the range are a
check: the model should predict a peak above 0.40 for the pulse cut at the time of the stop.

Error on the 13 test runs of `test00` with a known peak, target log D_max:

| Runs in the fit | rms error in D_max | largest | rms as a fraction of D_max |
|---|---|---|---|
| 33 (`batch00`) | 0.0093 | 0.024 | 0.08 |
| 34 (`batch00` and six runs of `batch01`) | 0.0080 | 0.018 | 0.085 |
| 43 (`batch00` and `batch01`), target log of D_max over 9/16 Ca_E | 0.0063 | 0.017 | 0.10 |

`test00` was used to choose between the two ways of treating these runs, so a second test set
(`test01`) is needed for the final error.

Figures of the model: `manuscript/figures/scripts/plotSurrogate.py`.

## Last round (2026-11-24)

`jobs_round2.txt` holds `batch02`, `test01` and the two relaxation reruns of study 04 at 40 cells
per radius (`../04-levelSetCurvature/runs/relax_cpr40_rerun` with 15 re-distancing steps and
`relax_cpr40_n40_rerun` with 40, no field, to t = 0.4, not watched). Started with
`./Allrun round2`. With these the map has 70 runs for the fit and 30 test runs, and no further
runs are planned.

With the 43 runs of `batch00` and `batch01` the leave-one-out error is 0.023 in D_max (largest
0.063) for the target log of D_max over 9/16 Ca_E, which is now the best of the four targets.
The leave-one-out errors are larger than the test errors because `batch01` put runs at the
edges of the ranges, where a run that is left out has no neighbours.

## Final result (2026-11-24): 100 runs, no further runs planned

The last round finished at 05:25 (4.9 h for 32 jobs, 7 at a time, no pauses).

Two runs of `batch02` are set aside, because the drop does not stay whole and the mesh does not
resolve what happens. `collect.py` flags them in the column `shed`: the lengths L or B from the
0.5 crossing differ from the volume-based Lv or Bv by more than 0.02 radii at some time (at most
0.013 radii in the 98 other runs).

- m069 (Ca_E 0.202, Oh 0.055, lambda 0.11, t_p 9.78): the ends become pointed at the peak
  (D_max 0.357 at 3.85 t_ic) and a thread one cell wide then leaves each end along the axis.
- m060 (Ca_E 0.430, Oh 2.68, lambda 0.014, t_p 6.51): a sheet one cell thick leaves the drop at
  the equator from about 4 t_ic, and the deformation stalls at 0.226.

Fit: 55 runs with a known peak (33 + 10 + 12). 13 runs left the range. The target is chosen by
leave-one-out within the first set (33 runs): ln D_max 0.018, D_max 0.033, ratio 0.039, ln ratio
0.039. The earlier rule (leave-one-out with all runs) changed its choice at every batch, because
the placed runs sit at the edges and are hard to predict for every target.

| Test set | Runs with a known peak | rms error in D_max | largest | rms as a fraction of D_max |
|---|---|---|---|---|
| `test00` | 13 | 0.0034 | 0.0067 | 0.059 |
| `test01` | 15 | 0.0095 | 0.0300 | 0.038 |
| both | 28 | 0.0073 | 0.0300 | 0.049 |

Error on the 28 test runs against the runs in the fit: 0.024 (first set, 33 runs), 0.018 (43 runs),
0.007 (55 runs). The rms of error/std is 0.48, so the standard deviation of the model is about
twice its error. Of the 15 runs that left the range, 12 are predicted above 0.40 at the stop.
A model without lambda has a test error of 0.017.

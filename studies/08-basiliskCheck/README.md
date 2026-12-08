# Study 08: the two pulses computed with Basilisk

The two pulses of `../05-forcedChecks` are computed with a second code, Basilisk
(http://basilisk.fr), to check the response of interDielectricFoam in time. This is the
comparison of the figure "Deformation against time for the two pulses" in the verification
section of the paper.

| Run | Case |
|---|---|
| `pulseA` | Ca_E 0.4, Oh 0.1, lambda 0.1, pulse 1.25 t_ic |
| `pulseB` | Ca_E 0.4, Oh 1, lambda 0.1, pulse 3 t_ic |

## Code

`pulsedDrop.c` is an axisymmetric leaky-dielectric drop between two plane electrodes. It uses

- the centred Navier-Stokes solver with two phases and a geometric volume-of-fluid advection,
- surface tension with a curvature from height functions,
- the charge-conservative scheme of Lopez-Herrera, Popinet and Herrada (2011), with the charge
  advected with the flow and conduction solved implicitly together with Gauss's law,
- the divergence of the Maxwell stress for the electric force,
- an adaptive quadtree mesh, with the interface at the finest level.

Half of the drop is computed. The field points along x, the plane x = 0 is the mid-plane of the
drop and the electrode is at x = L0. Lengths are in drop radii and times in inertio-capillary
times, so the viscosity of the surrounding liquid is the Ohnesorge number and the field is the
square root of Ca_E. The parameters and the output are listed at the top of the source. Some
comments in the source refer to earlier tests that are not part of this repository.

## Set-up of the two runs

The set-up matches the OpenFOAM runs.

| | Basilisk | interDielectricFoam |
|---|---|---|
| Conductivity ratio | `R=1e4` | `sgmD 1e6`, `sgmC 100` |
| Permittivity ratio | `S=2` | `epsD 2`, `epsC 1` |
| Conductivity of the surrounding liquid | `Kc=3.1623` in units of eps_c/t_ic | `sgmC 100`, which is 3.1623 in the same units |
| Electrodes and outer boundary | 10 radii (`L0=10`) | 10 radii |
| Averages of permittivity and conductivity | harmonic (`mix=1`) | harmonic |
| Cells per radius at the interface | 51 (`level=9`) | 40 |

## Running

Basilisk has to be installed (see http://basilisk.fr/src/INSTALL). The runs of the paper used
the tarball of 2026-11-17. Then

```bash
BASILISK=/path/to/basilisk/src ./build.sh
```

```bash
./Allrun
```

Each run takes about 12 minutes on one core. `Allrun` writes the Basilisk output to
`basilisk/<run>` (not stored here) and then calls `interfaceDeformation.py`, which writes the
files kept in `runs/<run>`. The stored runs also wrote ParaView output every 0.25 t_ic
(`dtvtk=0.25`), which `Allrun` leaves out.

| File | Content |
|---|---|
| `D.csv` | t, L, B, D and the largest radius, measured on the interfaces stored every 0.5 t_ic. L is taken on the axis and B on the plane x = 0, as in the OpenFOAM runs. |
| `Dlog.csv` | The log of Basilisk every 0.05 t_ic. Its B is the largest radius of the drop. |
| `caseParameters` | The parameters of the run as Basilisk wrote them. |

The two runs were made on 2026-11-17. The source stored here was last changed on 2026-11-18.
According to the project notes that change concerned only the rule that stops a run, which
does not affect the deformation history.

## Results (2026-12-07)

`comparison.txt` is the output of `manuscript/figures/scripts/plotCodeComparison.py`, which also
draws the figure.

`pulseB` (viscous). The two codes agree over the whole run. D differs by less than 0.005 at
every stored time. It is 0.340 at the end of the pulse in both codes, and the peak is 0.347 at
3.15 t_ic in both.

`pulseA` (inertial). The two codes agree within 0.005 up to 1.0 t_ic. Afterwards Basilisk gives
the larger deformation.

| t/t_ic | D, interDielectricFoam | D, Basilisk | Difference |
|---|---|---|---|
| 0.5 | 0.098 | 0.093 | -0.005 |
| 1.0 | 0.277 | 0.279 | +0.002 |
| 1.5 | 0.428 | 0.439 | +0.011 |
| 2.0 | 0.440 | 0.459 | +0.019 |
| 2.5 | 0.357 | 0.388 | +0.031 |
| 3.0 | 0.152 | 0.189 | +0.037 |

The drop of interDielectricFoam stops elongating earlier and retracts earlier. The peak of
interDielectricFoam is 0.445 at 1.80 t_ic. The Basilisk interfaces at 2.0 and 2.5 t_ic are
thinner at the middle of the drop than near its ends, so the log of Basilisk, which uses the
largest radius, gives a lower bound there. Its peak is 0.460 at 1.85 t_ic. The peak of Basilisk
with B on the plane x = 0 lies between two stored interfaces and is not known more closely.
A rerun with `dtshape=0.05` would give it.

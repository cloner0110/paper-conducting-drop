# Peak deformation of a conducting drop under a single electric pulse

Source of the paper, with the cases and the scripts behind every number and figure in it.

Authors: Amirhossein Taran (University College Dublin) and Esmail Dabirian (Islamic Azad
University, Sari Branch).

The simulations use interDielectricFoam, a leaky-dielectric volume-of-fluid solver for
OpenFOAM v2312. The solver has its own repository:
https://github.com/cloner0110/interDielectricFoam

All runs of the paper were made with commit `d25e18e` of the solver.

## What is here

| Folder | Content |
|---|---|
| `manuscript/` | LaTeX source of the paper, the figures, and the scripts that draw them. |
| `caseTemplate/` | The base case. Every case of the paper is made from it by `studies/tools/setupCase.py`. |
| `studies/tools/` | Scripts that set up a case, run it, measure the deformation and manage a queue of runs. |
| `studies/00-hydroChecks/` | Drop with no field and the curvature of interFoam. |
| `studies/04-levelSetCurvature/` | The same tests with the level-set curvature. |
| `studies/05-forcedChecks/` | The two pulses of the figure of the response to one pulse, and a field that stays on. |
| `studies/06-pulseChecks/` | Effect of the cell size, the conductivity ratio and the distance to the electrodes. |
| `studies/07-pulseMap/` | The 100 runs of the map, the regression script and the numbers quoted in the paper. |
| `studies/08-basiliskCheck/` | The two pulses of study 05 computed with a second code, Basilisk, with its source and results. |

Fields and meshes are not stored, so the repository stays small. Each run folder under
`studies/*/runs/` keeps only its parameters (`caseParameters`), its deformation history
(`D.csv`) and, for the runs of the map, the reason the run was stopped (`stopReason`). The mesh
of a case is made again by `blockMesh` when the case is run.

## Running a case

With OpenFOAM v2312 loaded and the solver built:

```bash
python3 studies/tools/setupCase.py myCase --Ca 0.4 --Oh 0.1 --lam 0.1 --sgmD 1e6 --sgmC 100 --cpr 40 --tpIc 1.25 --tendIc 3.2 --writeIc 0.05 --np 1 --curvature levelSet --levelSet "nRedistanceIter 40;"
```

```bash
studies/tools/runCase.sh myCase 1
```

This is the inertial pulse of the paper (electric capillary number 0.4, Ohnesorge number 0.1,
viscosity ratio 0.1, pulse length 1.25 inertio-capillary times, 40 cells per radius). It takes
about 45 minutes on one core. The deformation history is written to `myCase/D.csv`.

Each study has an `Allrun` script and a `README.md` with its results. The job lists
(`jobs*.txt`) hold one case per line.

## The map and the regression

`studies/07-pulseMap/README.md` describes the steps. In short:

- `design.py` writes the first set of 40 pulses (Latin hypercube).
- `Allrun <batch>` runs a job list.
- `collect.py` writes `results.csv`, one line per run, from the run folders.
- `surrogate.py` fits the Gaussian-process regression, tests it and chooses new pulses.
- `paperNumbers.py` prints the numbers quoted in Section 5 of the paper into `paperNumbers.txt`.
- `limitModels.txt` and `dropSize.txt` hold the numbers quoted in Section 6. They are printed by
  the figure scripts `plotLimits.py` and `plotDropSize.py`.

The regression and the figures need Python 3 with the packages of `requirements.txt`:

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
```

```bash
.venv/bin/python studies/07-pulseMap/surrogate.py
```

## Figures and paper

```bash
cd manuscript/figures/scripts && for f in plotCurvature plotCodeComparison plotPulseResponse plotSurrogate plotImpulse plotLimits plotDropSize; do ../../../.venv/bin/python $f.py; done
```

```bash
cd manuscript && latexmk -pdf article.tex
```

The views of the drop in the figure of the response to one pulse are drawn by
`plotPulseResponse.py` from the outlines of the images in `manuscript/figures/snapshots/`.
These images are rendered with ParaView by `studies/tools/renderDrop.py` from the fields of
the two runs, which are not stored here.

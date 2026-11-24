#!/usr/bin/env python3
"""Gaussian-process regression of the peak deformation of a drop under one pulse.

Usage (from the repository root, on the laptop):
  .venv/bin/python studies/07-pulseMap/surrogate.py
        fit, test and report
  .venv/bin/python studies/07-pulseMap/surrogate.py --next 15 --batch batch02
        also choose the next 15 runs and write batches/batch02.csv and jobs_batch02.txt
  .venv/bin/python studies/07-pulseMap/surrogate.py --testNext 15 --batch test01
        also write a test set of 15 pulses with a moderate predicted peak

What the script does, step by step.

1. Data. results.csv has one line per run: the four inputs (Ca_E, Oh, lambda, t_p/t_ic) and
   the peak deformation D_max. Runs named t... are test runs and are never used for the fit.

2. Inputs. Each input is mapped to the interval 0 to 1 (Oh, lambda and t_p on a logarithmic
   scale), so that a distance of 0.1 means the same along every input.

3. Runs that left the range. A run whose drop grew past 1.9 radii was stopped, and its peak
   is not known. These runs are not used for the fit. They are used as a check: a pulse cut
   at the time of the stop already takes the drop to the edge of the range, so the model
   should predict a large peak there. Runs in which the drop sheds liquid (column shed of
   results.csv) are not used either, because the drop does not stay whole.

4. Target. A Gaussian process works best on a smooth function of order one. Four choices
   are compared: D_max itself, the ratio D_max / (9/16 Ca_E) to the steady small-deformation
   value, and the logarithms of the two. The choice is made by leave-one-out (step 6) within
   the first set of runs (batch00), which fills the ranges evenly. The runs placed later sit
   at the edges of the ranges and where the model was unsure, so their leave-one-out errors
   are large for every target and do not separate the targets.

5. Model. A Gaussian process (GP) treats the unknown function as random, with a rule (the
   kernel) for how much two points resemble each other as a function of their distance:
       kernel = variance * Matern(distance / length scales) + noise
   - one length scale per input: a short length scale means the output changes quickly along
     that input, a long one means that input matters little;
   - the noise term lets the model accept that the simulations carry a small error;
   - the variance, the length scales and the noise are found by maximising the likelihood
     of the data. Nothing is tuned by hand.
   The GP returns a mean (the prediction) and a standard deviation (how unsure it is).

6. Leave-one-out test. Each run is removed in turn, the model is fitted to the others, and
   the removed run is predicted. The errors show how well the model predicts runs it has
   not seen, without spending any new run.

7. Test runs. The error that counts is the one on runs the model has never seen. It is
   given as a difference in D_max and as a fraction of D_max.

8. Next runs. New runs go where the model is least sure of D_max as a fraction of its value,
   among the pulses whose predicted peak lies between 0.08 and 0.35. Weaker pulses hardly
   deform the drop, and stronger ones are likely to leave the range. The runs are shared
   equally between three bands of the predicted peak (BANDS), so that small, moderate and
   large deformations all get new runs. They are chosen one at a time. After each choice the
   model is told its own prediction there, so that the next choice goes elsewhere.
"""
import argparse
import csv
import glob
import json
import os

import numpy as np
from scipy.stats import qmc
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel

import design

HERE = os.path.dirname(os.path.abspath(__file__))
D_EDGE = 0.40                    # a predicted peak above this value is read as "leaves the range"
BANDS = ((0.08, 0.15), (0.15, 0.25), (0.25, 0.35))   # new runs are shared between these bands of the predicted peak
NAMES = [r[0] for r in design.RANGES]


def load(path):
    """Runs, inputs, peak deformation, flags (peak known, test run, left the range) and last time."""
    rows = list(csv.DictReader(open(path)))
    X = np.array([[float(r[k]) for k in NAMES] for r in rows])
    D = np.array([float(r["Dmax"]) for r in rows])
    long = np.array([r["inRange"] != "1" for r in rows])                  # left the range
    inside = ~long & np.array([r.get("shed", "0") != "1" for r in rows])    # whole drop, peak known
    test = np.array([r["run"].startswith("t") for r in rows])
    tstop = np.array([float(r["tendIc"]) for r in rows])
    return np.array([r["run"] for r in rows]), X, D, inside, test, tstop, long


def to_unit(X):
    """Inputs on the interval 0 to 1 (inverse of design.to_inputs)."""
    cols = []
    for k, (_, lo, hi, scale) in enumerate(design.RANGES):
        if scale == "log":
            cols.append(np.log(X[:, k] / lo) / np.log(hi / lo))
        else:
            cols.append((X[:, k] - lo) / (hi - lo))
    return np.column_stack(cols)


# Targets: forward transform of D, and the mean and standard deviation of D from those of y.
def steady(X):
    return 9.0 / 16.0 * X[:, 0]          # small-deformation steady value for a conductor


TARGETS = {
    "D": (lambda D, X: D, lambda m, s, X: (m, s)),
    "ratio": (lambda D, X: D / steady(X), lambda m, s, X: (m * steady(X), s * steady(X))),
    "log": (lambda D, X: np.log(D), lambda m, s, X: (np.exp(m), np.exp(m) * s)),
    "logratio": (lambda D, X: np.log(D / steady(X)),
                 lambda m, s, X: (np.exp(m) * steady(X), np.exp(m) * steady(X) * s)),
}


def fit(U, y, restarts=5, kernel=None):
    """Fit a GP. With a given kernel the kernel is kept as it is (no new optimisation)."""
    if kernel is None:
        kernel = (ConstantKernel(1.0, (1e-2, 1e2))
                  * Matern(length_scale=[0.5] * U.shape[1], length_scale_bounds=(0.05, 20.0), nu=2.5)
                  + WhiteKernel(1e-3, (1e-6, 1e-1)))
        gp = GaussianProcessRegressor(kernel, normalize_y=True, n_restarts_optimizer=restarts,
                                      random_state=0)
    else:
        gp = GaussianProcessRegressor(kernel, normalize_y=True, optimizer=None)
    return gp.fit(U, y)


def predict_D(gp, target, X):
    m, s = gp.predict(to_unit(X), return_std=True)
    return TARGETS[target][1](m, s, X)


def leave_one_out(X, D, target):
    """Prediction of every run from a model fitted without it."""
    forward = TARGETS[target][0]
    U, y = to_unit(X), forward(D, X)
    pred = np.zeros(len(D))
    for i in range(len(D)):
        keep = np.arange(len(D)) != i
        gp = fit(U[keep], y[keep], restarts=1)
        pred[i] = predict_D(gp, target, X[i:i + 1])[0][0]
    return pred


def errors(pred, D):
    """rms and largest difference in D, and rms difference as a fraction of D."""
    e = pred - D
    return float(np.sqrt(np.mean(e**2))), float(np.abs(e).max()), float(np.sqrt(np.mean((e / D)**2)))


def at_stop(X, tstop):
    """The pulse of a run that left the range, cut at the time the run was stopped."""
    Xs = X.copy()
    Xs[:, 3] = np.minimum(Xs[:, 3], tstop)
    return Xs


def choose_next(gp, target, X, D, n, seed=1):
    """n new points, one at a time, where std(D)/D is largest, taking the bands of the predicted peak in turn."""
    forward = TARGETS[target][0]
    cand = design.to_inputs(qmc.Sobol(d=X.shape[1], seed=seed).random_base2(12))   # 4096 candidates
    Xa, Da, chosen = X.copy(), D.copy(), []
    for i in range(n):
        lo, hi = BANDS[i % len(BANDS)]
        m, s = predict_D(gp, target, cand)
        score = np.where((m > lo) & (m < hi), s / np.maximum(m, 1e-6), 0.0)
        k = int(np.argmax(score))
        chosen.append(cand[k])
        # tell the model its own prediction at the chosen point, keeping the kernel
        Xa = np.vstack((Xa, cand[k]))
        Da = np.append(Da, m[k])
        gp = fit(to_unit(Xa), forward(Da, Xa), kernel=gp.kernel_)
    return np.array(chosen)


def choose_test(gp, target, n, seed):
    """n random pulses among those with a predicted peak between 0.1 and D_EDGE."""
    cand = design.to_inputs(np.random.default_rng(seed).random((4000, len(NAMES))))
    m, _ = predict_D(gp, target, cand)
    return cand[(m > 0.1) & (m < D_EDGE)][:n]


def test_sets(runs, pattern="test*.csv"):
    """Name of the set of each run, from batches/test*.csv (or another pattern)."""
    sets = {}
    for path in sorted(glob.glob(os.path.join(HERE, "batches", pattern))):
        for r in csv.DictReader(open(path)):
            sets[r["run"]] = os.path.basename(path)[:-4]
    return np.array([sets.get(r, "") for r in runs])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results", default=os.path.join(HERE, "results.csv"))
    p.add_argument("--target", default=None, help="D, ratio, log or logratio (default: best in leave-one-out)")
    p.add_argument("--next", type=int, default=0, help="number of new runs to choose")
    p.add_argument("--testNext", type=int, default=0, help="number of new test runs to choose")
    p.add_argument("--batch", default=None, help="name of the new batch, for example batch02 or test01")
    p.add_argument("--seed", type=int, default=20261125, help="seed of the new test runs")
    a = p.parse_args()

    runs, X, D, inside, test, tstop, long = load(a.results)
    use = ~test & inside                 # runs of the fit: peak known
    left = ~test & long                  # runs that left the range: check only
    shed = ~inside & ~long               # runs in which the drop sheds liquid: not used
    print("%d runs for the fit, %d runs that left the range, %d runs with shed liquid (%s), %d test runs"
          % (use.sum(), left.sum(), shed.sum(), " ".join(runs[shed]), test.sum()))

    # Choice of the target: leave-one-out within the first set of runs
    first = use & (test_sets(runs, "batch00.csv") == "batch00")
    print("\nLeave-one-out errors in D_max within the first set (%d runs):" % first.sum())
    print("  target     rms      largest   rms as a fraction of D_max")
    best, compare = None, {}
    for target in TARGETS:
        compare[target] = errors(leave_one_out(X[first], D[first], target), D[first])
        print("  %-9s  %.4f   %.4f    %.3f" % ((target,) + compare[target]))
        if best is None or compare[target][0] < best[1]:
            best = (target, compare[target][0])
    target = a.target or best[0]
    print("target used: %s" % target)

    # Leave-one-out with all the runs of the fit, for the target used
    loo = {target: leave_one_out(X[use], D[use], target)}
    print("Leave-one-out with all %d runs: rms %.4f, largest %.4f, rms as a fraction of D_max %.3f"
          % ((use.sum(),) + errors(loo[target], D[use])))
    summary = {"target": target, "runsFit": int(use.sum()), "runsLeftRange": int(left.sum()),
               "runsShed": list(runs[shed]), "leaveOneOutFirstSet": {t: dict(zip(("rms", "largest", "rmsFraction"), v))
                                       for t, v in compare.items()},
               "leaveOneOut": dict(zip(("rms", "largest", "rmsFraction"),
                                       errors(loo[target], D[use])))}

    gp = fit(to_unit(X[use]), TARGETS[target][0](D[use], X[use]))
    print("\nFitted kernel: %s" % gp.kernel_)
    print("Length scales on the 0-to-1 inputs (short = strong effect):")
    for name, ls in zip(NAMES, gp.kernel_.k1.k2.length_scale):
        print("  %-5s %.2f" % (name, ls))
    summary["kernel"] = str(gp.kernel_)

    with open(os.path.join(HERE, "leaveOneOut.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "Dmax", "predicted"])
        for name, d, q in zip(runs[use], D[use], loo[target]):
            w.writerow([name, "%.5f" % d, "%.5f" % q])

    # Runs that left the range: prediction for the pulse cut at the stop
    for label, sel in (("Fit runs", left), ("Test runs", test & long)):
        if sel.any():
            m, _ = predict_D(gp, target, at_stop(X[sel], tstop[sel]))
            print("\n%s that left the range: %d of %d predicted above %.2f at the stop (%s)"
                  % (label, (m > D_EDGE).sum(), sel.sum(), D_EDGE, " ".join("%.2f" % v for v in m)))
            summary[label + " that left the range"] = {"runs": int(sel.sum()),
                                                        "predictedAboveEdge": int((m > D_EDGE).sum())}

    # Test runs with a known peak, per test set
    sets = test_sets(runs)
    with open(os.path.join(HERE, "testPredictions.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "set", "Dmax", "predicted", "std"])
        for name in sorted(set(sets[test & inside])):
            sel = test & inside & (sets == name)
            m, sd = predict_D(gp, target, X[sel])
            rms, big, rel = errors(m, D[sel])
            z = float(np.sqrt(np.mean(((m - D[sel]) / sd)**2)))
            print("\n%s, %d runs with a known peak: rms error %.4f, largest %.4f, "
                  "rms as a fraction of D_max %.3f, rms of error/std %.2f"
                  % (name, sel.sum(), rms, big, rel, z))
            for row in zip(runs[sel], [name] * sel.sum(), D[sel], m, sd):
                w.writerow([row[0], row[1]] + ["%.5f" % v for v in row[2:]])
            summary[name] = {"runs": int(sel.sum()), "rms": rms, "largest": big,
                             "rmsFraction": rel, "rmsErrorOverStd": z}
    sel = test & inside
    if sel.any():
        m, sd = predict_D(gp, target, X[sel])
        rms, big, rel = errors(m, D[sel])
        z = float(np.sqrt(np.mean(((m - D[sel]) / sd)**2)))
        print("\nall test runs with a known peak (%d): rms error %.4f, largest %.4f, "
              "rms as a fraction of D_max %.3f, rms of error/std %.2f" % (sel.sum(), rms, big, rel, z))
        summary["testAll"] = {"runs": int(sel.sum()), "rms": rms, "largest": big,
                              "rmsFraction": rel, "rmsErrorOverStd": z}
    with open(os.path.join(HERE, "model.json"), "w") as f:
        json.dump(summary, f, indent=1)

    if a.next:
        new = choose_next(gp, target, X[use], D[use], a.next)
        first = 1 + max(int(r[1:]) for r in runs if r.startswith("m"))
        names = design.write_batch(a.batch, first, new)
    elif a.testNext:
        new = choose_test(gp, target, a.testNext, a.seed)
        first = 1 + max(int(r[1:]) for r in runs if r.startswith("t"))
        names = design.write_batch(a.batch, first, new, prefix="t")
    if a.next or a.testNext:
        print("\n%s: runs %s to %s written" % (a.batch, names[0], names[-1]))
        m, sd = predict_D(gp, target, new)
        for name, row, mi, si in zip(names, new, m, sd):
            print("  %s  Ca_E %.3f  Oh %.3f  lambda %.3f  t_p %5.2f   predicted D %.3f +- %.3f"
                  % ((name,) + tuple(row) + (mi, si)))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Numbers quoted in Sections 5.2 and 5.3 of the manuscript, from the runs and the final model.

Usage (from the repository root, after surrogate.py):
  .venv/bin/python studies/07-pulseMap/paperNumbers.py > studies/07-pulseMap/paperNumbers.txt
"""
import csv, json, sys, warnings
warnings.filterwarnings("ignore")
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import surrogate as s
rows = list(csv.DictReader(open("studies/07-pulseMap/results.csv")))
runs, X, D, inside, test, tstop, long = s.load("studies/07-pulseMap/results.csv")
num = np.array([int(r[1:]) for r in runs])
use = ~test & inside
print("fit runs: D_max from %.4f to %.4f" % (D[use].min(), D[use].max()))
print("all runs with a known peak: D_max from %.4f to %.4f" % (D[inside].min(), D[inside].max()))
print("runs that left the range (%d): D at the stop %.3f to %.3f; Ca_E from %.3f; stop time %.2f to %.2f"
      % (long.sum(), D[long].min(), D[long].max(), X[long, 0].min(), tstop[long].min(), tstop[long].max()))
for name, sel in (("batch00", (num < 40) & ~test), ("batch01", (num >= 40) & (num < 55) & ~test),
                  ("batch02", (num >= 55) & ~test), ("test00", test & (num < 15)), ("test01", test & (num >= 15))):
    print("%s: %d runs, %d peak known, %d left range, %d shed; below 0.1: %d" % (
        name, sel.sum(), (sel & inside).sum(), (sel & long).sum(), (sel & ~inside & ~long).sum(), (sel & inside & (D < 0.1)).sum()))
# overshoot: ratio D_max / D(t_p) for runs with a known peak
Dtp = np.array([float(r["Dtp"]) for r in rows]); tmax = np.array([float(r["tmaxIc"]) for r in rows])
k = inside & (tmax > X[:, 3])
ratio = D[k] / Dtp[k]
print("peak after the pulse in %d of %d runs with a known peak" % (k.sum(), inside.sum()))
for lo, hi in ((0.05, 0.15), (0.15, 0.5), (0.5, 1.5), (1.5, 3.1)):
    q = k & (X[:, 1] >= lo) & (X[:, 1] < hi) & (X[:, 3] < 1.5)
    if q.any():
        print("  Oh %.2f-%.2f, t_p < 1.5: %d runs, D_max/D(t_p) from %.2f to %.2f, median %.2f" % (lo, hi, q.sum(), (D[q]/Dtp[q]).min(), (D[q]/Dtp[q]).max(), np.median(D[q]/Dtp[q])))
# final model
target = json.load(open("studies/07-pulseMap/model.json"))["target"]
gp = s.fit(s.to_unit(X[use]), s.TARGETS[target][0](D[use], X[use]))
def pred(ca, oh, lam, tp):
    P = np.array([[ca, oh, lam, tp]])
    m, sd = s.predict_D(gp, target, P)
    return m[0], sd[0]
print("effect of lambda (model), D_max at lambda = 0.01, 0.1, 1:")
for ca, oh, tp in ((0.2, 0.1, 2.0), (0.3, 0.1, 1.0), (0.3, 1.0, 3.0), (0.2, 1.0, 10.0), (0.4, 0.3, 1.0), (0.1, 0.1, 5.0)):
    v = [pred(ca, oh, lam, tp) for lam in (0.01, 0.1, 1.0)]
    print("  Ca %.1f Oh %.1f tp %4.1f: %s" % (ca, oh, tp, "  ".join("%.3f+-%.3f" % t for t in v)))
# sweep over the box: spread of D_max with lambda relative to the mean, where 0.05 < D < 0.4
rng = np.random.default_rng(0)
import design
P = design.to_inputs(rng.random((4000, 4)))
out = []
for lam in (0.01, 0.1, 1.0):
    Q = P.copy(); Q[:, 2] = lam
    out.append(s.predict_D(gp, target, Q)[0])
out = np.array(out)
ok = (out.mean(0) > 0.05) & (out.mean(0) < 0.4)
spread = (out.max(0) - out.min(0)) / out.mean(0)
print("lambda 0.01 to 1 changes D_max by: median %.1f%%, 90th percentile %.1f%%, largest %.1f%% (pulses with 0.05 < D < 0.4, %d points)" % (
    100*np.median(spread[ok]), 100*np.percentile(spread[ok], 90), 100*spread[ok].max(), ok.sum()))
print("sign: D(lam=1) - D(lam=0.01) > 0 in %.0f%% of these" % (100*np.mean((out[2]-out[0])[ok] > 0)))
# longest safe pulse (running maximum along t_p), lambda = 0.1
TP = np.logspace(-1, 1, 401)
print("longest pulse with D_max below D_s (lambda = 0.1), t_p/t_ic; '>10' if all pulses up to 10 are below:")
for oh in (0.1, 1.0):
    for ca in (0.15, 0.2, 0.25, 0.3, 0.4, 0.5):
        P = np.column_stack((np.full(401, ca), np.full(401, oh), np.full(401, 0.1), TP))
        m = np.maximum.accumulate(s.predict_D(gp, target, P)[0])
        res = []
        for ds in (0.1, 0.2, 0.3):
            above = np.where(m > ds)[0]
            res.append(">10" if len(above) == 0 else "%.2f" % TP[above[0]])
        print("  Oh %.1f Ca %.2f: D_s 0.1: %s   0.2: %s   0.3: %s   | D_max at t_p=10: %.3f" % (oh, ca, res[0], res[1], res[2], m[-1]))
# plateau values at long pulses: model at t_p = 10, compare 9/16 Ca
for oh in (0.1, 1.0):
    for ca in (0.1, 0.15, 0.2):
        m10 = pred(ca, oh, 0.1, 10.0); print("  Oh %.1f Ca %.2f: model at t_p=10: %.3f +- %.3f; 9/16 Ca = %.3f" % (oh, ca, m10[0], m10[1], 9/16*ca))
print("length scales", np.round(gp.kernel_.k1.k2.length_scale, 2), "noise", gp.kernel_.k2.noise_level)

# product Ca_E t_p/t_ic at the longest safe pulse, lambda = 0.1
print("product Ca_E t_p/t_ic at the longest pulse with D_max below D_s (lambda = 0.1):")
for oh in (0.1, 1.0):
    for ds in (0.1, 0.2, 0.3):
        res = []
        for ca in (0.25, 0.3, 0.4, 0.5):
            P = np.column_stack((np.full(401, ca), np.full(401, oh), np.full(401, 0.1), TP))
            m = np.maximum.accumulate(s.predict_D(gp, target, P)[0])
            above = np.where(m > ds)[0]
            res.append("%.2f" % (ca * TP[above[0]]) if len(above) else ">")
        print("  Oh %.1f D_s %.1f: Ca_E 0.25, 0.3, 0.4, 0.5 -> %s" % (oh, ds, "  ".join(res)))
# model without the viscosity ratio
keep = [0, 1, 3]
U = s.to_unit(X)[:, keep]
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
kernel = (ConstantKernel(1.0, (1e-2, 1e2)) * Matern(length_scale=[0.5] * 3, length_scale_bounds=(0.05, 20.0), nu=2.5)
          + WhiteKernel(1e-3, (1e-6, 1e-1)))
g3 = GaussianProcessRegressor(kernel, normalize_y=True, n_restarts_optimizer=5, random_state=0).fit(U[use], np.log(D[use]))
sel = test & inside
m3 = np.exp(g3.predict(U[sel]))
m4 = s.predict_D(gp, target, X[sel])[0]
print("model without lambda: test rms %.4f, largest %.4f, fraction %.3f (with lambda: %.4f, %.4f, %.3f)"
      % (s.errors(m3, D[sel]) + s.errors(m4, D[sel])))

# test error with the first set only, and with the first two sets
sel = test & inside
for label, k in (("first set", use & (num < 40)), ("first and second set", use & (num < 55)), ("all", use)):
    g = s.fit(s.to_unit(X[k]), s.TARGETS[target][0](D[k], X[k]))
    print("fit to the %s (%d runs): test rms %.4f, largest %.4f, fraction %.3f"
          % ((label, k.sum()) + s.errors(s.predict_D(g, target, X[sel])[0], D[sel])))

# curves of Figure peakAgainstPulse (running maximum along t_p, lambda = 0.1)
def curve(ca, oh):
    P = np.column_stack((np.full(401, ca), np.full(401, oh), np.full(401, 0.1), TP))
    return np.maximum.accumulate(s.predict_D(gp, target, P)[0])

print("curves (running maximum), lambda = 0.1:")
for oh in (0.1, 1.0):
    for ca in (0.1, 0.2, 0.3, 0.4):
        m = curve(ca, oh)
        flat = TP[np.where(m >= 0.98 * m[-1])[0][0]]
        above = np.where(m > 0.4)[0]
        print("  Oh %.1f Ca %.1f: D_max at t_p = 0.1, 1, 10: %.3f %.3f %.3f; within 2%% of its value at 10 from t_p = %.2f; passes 0.4 at t_p = %s"
              % (oh, ca, m[0], m[200], m[-1], flat, "%.2f" % TP[above[0]] if len(above) else "never"))
print("pulse strength that stays below D_s for every pulse length up to 10 t_ic (lambda = 0.1):")
cas = np.linspace(0.05, 0.5, 451)
for oh in (0.1, 1.0):
    top = np.array([curve(ca, oh)[-1] for ca in cas])
    print("  Oh %.1f: %s" % (oh, "  ".join("D_s %.1f: Ca_E %.3f" % (ds, cas[np.where(top > ds)[0][0]]) for ds in (0.1, 0.2, 0.3, 0.4))))

# longest safe pulse at Oh = 1 divided by that at Oh = 0.1 (lambda = 0.1)
print("longest safe pulse at Oh = 1 over that at Oh = 0.1:")
for ds in (0.1, 0.2, 0.3):
    res = []
    for ca in (0.25, 0.3, 0.4, 0.5):
        t = [TP[np.where(curve(ca, oh) > ds)[0][0]] for oh in (0.1, 1.0)]
        res.append(t[1] / t[0])
    print("  D_s %.1f: %s" % (ds, "  ".join("%.1f" % v for v in res)))

# peak deformation of the runs against the product Ca_E t_p/t_ic (no regression model);
# the same numbers are printed by manuscript/figures/scripts/plotImpulse.py
after = inside & (tmax > X[:, 3])
prod = X[:, 0] * X[:, 3]
print("runs with the peak after the pulse: %d; ratio D_max/(Ca_E t_p/t_ic) in bands of Oh:" % after.sum())
for lo, hi in ((0.0, 0.2), (0.2, 0.6), (0.6, 1.5), (1.5, 9.9)):
    q = after & (X[:, 1] >= lo) & (X[:, 1] < hi)
    print("  Oh %.1f to %.1f: %d runs, ratio from %.2f to %.2f, mean %.2f; product from %.3f to %.2f, Ca_E from %.2f to %.2f, t_p from %.2f to %.2f"
          % (lo, hi, q.sum(), (D[q] / prod[q]).min(), (D[q] / prod[q]).max(), (D[q] / prod[q]).mean(),
             prod[q].min(), prod[q].max(), X[q, 0].min(), X[q, 0].max(), X[q, 3].min(), X[q, 3].max()))

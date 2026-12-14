"""Cross-check derived quantities without running a flow solver."""
import csv
import numpy as np
from scipy.integrate import solve_ivp
from analysis import (MAP, HERE, D, X, T, w, fit, inside, independent, valid, runs,
                      oh, lam, predictions, limits, matched_peak, size_limit, size,
                      radius_prediction, line, pulse, ROOT)


def integrated_peak(duration, b):
    """Independent initial-value calculation of the normalised damped peak."""
    def solve(force, t_end, state):
        def rhs(u,y):
            return y[1], w**2*(force-y[0]-b*y[1])
        return solve_ivp(rhs,(0,t_end),state,events=lambda u,y:y[1],
                         rtol=1.e-10,atol=1.e-12)
    on = solve(1., duration, [0.,0.])
    off = solve(0., 6., on.y[:,-1])
    return max([on.y[0,-1]] + [x[0] for sol in (on,off) for x in sol.y_events[0]])


def main():
    assert (fit.sum(),valid.sum(),independent.sum()) == (55,28,15)
    assert not (fit & valid).any()
    archive = list(csv.DictReader(open(MAP/'testPredictions.csv')))
    assert [r['run'] for r in archive] == list(runs[valid])
    np.testing.assert_allclose(predictions(X[valid])[0],
                               [float(r['predicted']) for r in archive],atol=5.01e-6)
    for k,target in [(valid, .00733466),(independent, .00950993)]:
        error = predictions(X[k])[0]-D[k]
        assert abs(np.sqrt(np.mean(error**2))-target)<1.e-7
    print('Archived predictions and withheld errors agree.')
    k = inside & (D>=.01)
    pairs = list(zip(T[k],limits.tau(oh[k],lam[k])))
    delta = max(abs(integrated_peak(t,b)-matched_peak(t,b)) for t,b in pairs)
    print('Largest absolute difference in normalised damped peaks over 80 cases:',delta)
    assert delta<1.e-8
    for z in [.02,.1,.2,.4,.7,.95,.999]:
        theory = 9*w/16*np.exp(-z*np.arccos(z)/np.sqrt(1-z*z))
        assert abs(theory-9/16*matched_peak(1.e-5,2*z/w)/1.e-5)<1.e-7
    for tp in [.0003,.001]:
        a = size.radii(size.FIELD,2401)
        c,h,tic = size.groups(a,size.FIELD)
        d = 9*c/16*limits.oscillator(tp/tic)
        assert abs(a[d.argmax()]/radius_prediction(tp)-1.)<.001
    print('Short-pulse attenuation and radius formula agree with numerical limits.')
    rows = np.loadtxt(HERE/'crossings.csv',delimiter=',',skiprows=1)
    assert len(rows)==24
    for c,h,l,ds,mid,early,late in rows:
        curves=predictions(line(c,h,[mid,late,early],l))
        np.testing.assert_allclose(curves.diagonal(),ds,atol=1.e-6)
        assert max(predictions(line(c,h,np.geomspace(.1,mid-.00001,501),l))[0])<ds
    print('All 24 crossings, including the corresponding band edges, verified.')
    b = np.genfromtxt(ROOT/'studies/08-basiliskCheck/runs/pulseB/Dlog.csv',names=True,delimiter=',')
    for times,d in (pulse.load('pulseB'),(b['t'],b['D'])):
        assert abs(times[np.argmax(d>.3)]-2.65)<1.e-4
        assert np.interp(1.8,times,d)>.2
    for field,_,_ in size.FIELDS:
        _,out=size_limit(field,401)
        _,fine=size_limit(field,801)
        assert abs(np.nanmin(out[0])/np.nanmin(fine[0])-1.)<.0001
    print('Both viscous histories and all three duration minima verified.')


if __name__ == '__main__':
    main()

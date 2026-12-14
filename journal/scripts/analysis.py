"""Reproduce the revision from archived records. No flow solvers are invoked."""
from pathlib import Path
import csv
import sys
import warnings

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from sklearn.exceptions import ConvergenceWarning

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parent
MAP = ROOT / 'studies/07-pulseMap'
sys.path[:0] = [str(MAP), str(HERE / 'figures/scripts')]
import surrogate as sg
import plotLimits as limits
import plotDropSize as size
import plotPulseResponse as pulse
import figstyle

figstyle.plt.rcParams.update({'pdf.fonttype': 42})
warnings.filterwarnings('ignore', category=ConvergenceWarning, message='.*upper bound.*')
runs, X, D, inside, test, stop, outside = sg.load(MAP / 'results.csv')
fit = inside & ~test
valid = test & inside
independent = valid & (sg.test_sets(runs) == 'test01')
gp = sg.fit(sg.to_unit(X[fit]), np.log(D[fit]))
ca, oh, lam, T = X.T
w = limits.OMEGA
xstar = brentq(lambda x: np.tan(x) - 1.5*x, 0.1, 1.5)
Tstar = 2*xstar/w


def predictions(points, model=gp):
    """Pointwise conditional median and one-log-sigma bounds, including white noise."""
    mean, sd = model.predict(sg.to_unit(np.asarray(points)), return_std=True)
    return np.exp(np.array([mean, mean-sd, mean+sd]))


def line(c, h, t, l=0.1):
    return np.column_stack(np.broadcast_arrays(c, h, l, np.atleast_1d(t)))


def crossing(t, y, level):
    """First upward crossing by interpolation in log duration, along the last axis."""
    y = np.asarray(y)
    hits = y >= level
    j = np.maximum(1, hits.argmax(axis=-1))
    v0, v1 = [np.take_along_axis(y, k[..., None], axis=-1)[..., 0] for k in (j-1, j)]
    weight = np.divide(level-v0, v1-v0, out=np.zeros_like(v0), where=v1!=v0)
    x = t[j-1]*(t[j]/t[j-1])**weight
    return np.where(hits.any(axis=-1) & ~hits[..., 0], x, np.nan)


def roots(c, h, level):
    t = np.geomspace(.1,10,401)
    y = predictions(line(c,h,t))
    result = []
    for k, curve in enumerate(y):
        j = np.flatnonzero(curve >= level)
        if not len(j) or j[0] == 0:
            result.append(np.nan)
            continue
        i = j[0]
        result.append(brentq(lambda u: predictions(line(c,h,u))[k,0]-level,t[i-1],t[i]))
    assert np.allclose(result, crossing(t,y,level), rtol=.0005, equal_nan=True)
    return np.array(result)


def matched_peak(t, tau):
    """Unit step until t, then free decay. State is (D/D_eq, velocity) in t_ic units."""
    A = np.array([[0., 1.], [-w*w, -w*w*tau]])
    equilibrium = np.array([1.,0.])
    wd = w*np.sqrt(max(0, 1-(w*tau/2)**2))
    peak_time = np.pi/wd if wd else np.inf
    z = equilibrium - expm(A*min(t,peak_time)) @ equilibrium
    if t >= peak_time or z[1] <= 1.e-13:
        return z[0]
    def released(s):
        return expm(A*s) @ z
    # Positive displacement and velocity at release. The first free maximum
    # occurs within a half-cycle, or before the slow decay for real roots.
    delay = brentq(lambda s: released(s)[1], 0, min(peak_time, 10.))
    return released(delay)[0]


def radius_prediction(tp):
    return (size.GAMMA/size.RHO*(tp/Tstar)**2)**(1/3)


def size_curve(tp, field=size.FIELD):
    a = size.radii(field, n=1201)
    c,h,tic = size.groups(a,field)
    t = np.full_like(a,10.) if tp is None else tp/tic
    k = (t>=.1)&(t<=10)
    return a[k], predictions(line(c[k],h[k],t[k]))


def size_limit(field, n=401):
    a = size.radii(field, n=481)
    c,h,tic = size.groups(a,field)
    t = np.geomspace(.1,10,n)
    # Evaluate in blocks to bound memory during the radius sweep.
    values = []
    for i in range(0,len(a),24):
        # Broadcasted 2D coordinates must be flattened one coordinate at a time.
        grid = np.stack(np.broadcast_arrays(c[i:i+24,None],h[i:i+24,None],.1,t),axis=-1)
        y = predictions(grid.reshape(-1,4)).reshape(3,-1,n)
        values.append(crossing(t,y,size.LIMIT))
    return a, np.hstack(values)*tic


def crossing_table():
    rows = np.loadtxt(HERE/'crossings.csv', delimiter=',',skiprows=1)
    with open(HERE/'sections/crossingRows.tex','w') as f:
        for h in (.1,1.):
            if h == 1.:
                print(r'\midrule',file=f)
            for c in (.25,.3,.4,.5):
                group = rows[(rows[:,0]==c)&(rows[:,1]==h)]
                assert np.allclose(group[:,3],[.1,.2,.3])
                assert (group[:,5]<group[:,4]).all() and (group[:,4]<group[:,6]).all()
                values = [f'{c:.2f}',f'{h:g}',*[f'{v:.2f}' for v in group[:,4]],
                          f'{group[-1,5]:.2f}--{group[-1,6]:.2f}']
                print(' & '.join(values),r'\\',file=f)


def run():
    rows = list(csv.DictReader(open(MAP/'results.csv')))
    tmax, dtp = [np.array([float(r[k]) for r in rows]) for k in ('tmaxIc','Dtp')]
    for i,name in enumerate(runs):
        data = np.genfromtxt(MAP / 'runs' / name / 'D.csv', names=True, delimiter=',')
        assert abs(np.max(data['D'])-D[i]) < 5.01e-6
    print('Archived maxima checked:',len(rows))
    after = inside & (tmax>T)
    print('Post-pulse, delay > 0.05, gain > 0.004, both:',
          after.sum(),(after & (tmax-T>.05)).sum(),(after & (D-dtp>.004)).sum(),
          (after & (D-dtp>.004)&(tmax-T>.05)).sum())
    for mask in [oh<.15,oh>.5]:
        q = after & mask & (T<1.5)
        print('Short pulses',q.sum(),np.median(D[q]/dtp[q]))
    q = after & (oh<.2)
    r = D/(ca*T)
    for k in [q,q&(oh<.1),q&(oh>=.1),q&(T<.5),q&(tmax-T>.05)&(D-dtp>.004)]:
        print('Impulse n, min, mean, max, sample sd', k.sum(),r[k].min(),r[k].mean(),r[k].max(),r[k].std(ddof=1))
    print('x*, T*, prefactor',xstar,Tstar,Tstar**(-2/3))
    tau = limits.tau(oh,lam)
    inv = limits.oscillator(T)
    relax = -np.expm1(-T/tau)
    damp = np.array([matched_peak(t,b) for t,b in zip(T,tau)])
    for k in [inside & (D>=.01) & mask for mask in (D<.1,D>=.1,(D<.1)&(oh<.2),(D<.1)&(oh>1.5),oh>=0)]:
        print('Linear models, n',k.sum(),'RMSE in D, median absolute fractional error: inviscid, Stokes, matched')
        for f in [inv,relax,damp]:
            error = (f*ca*9/16-D)[k]
            print('  %.6f %.4f' % (np.sqrt(np.mean(error**2)),np.median(abs(error/D[k]))))
    print('Independent-case RMSE for the inviscid, relaxation and damped models')
    for f in (inv,relax,damp):
        print(sg.errors((f*ca*9/16)[independent],D[independent])[0])
    for select in [valid & ~independent, independent, valid]:
        p,lo,hi = predictions(X[select])
        print('Test n, errors, count within band',select.sum(),sg.errors(p,D[select]),sum((D[select]>=lo)&(D[select]<=hi)))
        for ds in [.1,.2,.3]:
            print('  level, within .02 (observed), false below, false above',ds,sum(abs(D[select]-ds)<=.02),
                  sum((p<ds)&(D[select]>=ds)),sum((p>=ds)&(D[select]<ds)))
    for cutoff in [.004,.01]:
        keep = fit & (D>=cutoff)
        model = sg.fit(sg.to_unit(X[keep]),np.log(D[keep]))
        print('Cutoff',cutoff,keep.sum(), 'RMSE independent and pooled',
              [sg.errors(predictions(X[k],model)[0],D[k])[0] for k in (independent,valid)])
    for k in [valid,independent]:
        raw = predictions(X[k])[0]
        envelope = np.array([predictions(line(c,h,np.geomspace(.1,t,401),l))[0].max() for c,h,l,t in X[k]])
        print('Running maximum, largest increase, RMSE',max(envelope-raw),sg.errors(envelope,D[k])[0])
    for name,h,t in [('pulseA',.1,1.25),('pulseB',1.,3.)]:
        times,d = pulse.load(name)
        print(name,'peak, switch, model and band',max(d),np.interp(t,times,d),predictions(line(.4,h,t))[:,0])
        if name=='pulseB':
            b = np.genfromtxt(ROOT/'studies/08-basiliskCheck/runs/pulseB/Dlog.csv',names=True,delimiter=',')
            for time in [1.8,2.65,2.8]:
                print(time,np.interp(time,times,d),np.interp(time,b['t'],b['D']),predictions(line(.4,h,time))[:,0])
    with open(HERE/'crossings.csv','w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['CaE','Oh','lambda','Ds','median_crossing','upper_curve_crossing','lower_curve_crossing'])
        for c in [.25,.3,.4,.5]:
            for h in [.1,1.]:
                for ds in [.1,.2,.3]:
                    mid,late,early=roots(c,h,ds)
                    writer.writerow([c,h,.1,ds,*['%.6f'%v for v in (mid,early,late)]])
                    print('Ca, Oh, Ds, crossing, early, late, impulse',c,h,ds,*np.round([mid,early,late,c*mid],5))
    crossing_table()
    for tp in [.0003,.001,.003,None]:
        a, (p,lo,hi) = size_curve(tp)
        i=p.argmax()
        if max(p)<=.4:
            print('Size',tp,'max, radius (um), largest drop',p[i],1e6*a[i],p[-1])
        else:
            print('Size',tp,'outside plotted range from (um)',1e6*a[p>.4][0])
        if tp in [.0003,.001]:
            c,h,tic = size.groups(a,size.FIELD)
            inviscid = 9*c/16*limits.oscillator(tp/tic)
            damped = 9*c/16*np.array([matched_peak(u,b) for u,b in zip(tp/tic,limits.tau(h,size.LAM))])
            for name,model in [('inviscid',inviscid),('damped',damped)]:
                print(name,'maximum, radius (um)',model.max(),1e6*a[model.argmax()])
            print('  predicted inviscid radius, 98% of GP peak span (um)',1e6*radius_prediction(tp),1e6*a[p>=.98*p[i]][[0,-1]])
    for field,_,_ in size.FIELDS:
        a,s = size_limit(field)
        i=np.nanargmin(s[0])
        print('Field',field,'min (ms), radius (um), Ca, T',1e3*s[0,i],1e6*a[i],size.groups(a[i],field)[0],s[0,i]/size.groups(a[i],field)[2])
    for h in [.1,1.]:
        for c in [.1,.2,.3,.4]:
            y=predictions(line(c,h,np.geomspace(.1,10,401)))[0]
            if y.max() <= .4:
                print('Ca, Oh, raw at 10 and envelope',c,h,y[-1],y.max())


if __name__ == '__main__':
    run()

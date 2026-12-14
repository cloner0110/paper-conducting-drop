"""Generate the revised plots, retaining the archived source figures and snapshots."""
import numpy as np
from analysis import (HERE, MAP, D, X, predictions, line, valid, independent,
                      size, size_curve, size_limit, radius_prediction, pulse, limits,
                      ca, oh, lam, T, inside, matched_peak, w)
from figstyle import plt, style, save, BLUE, MAGENTA
from matplotlib.ticker import FuncFormatter, NullFormatter
import plotImpulse as impulse

plain = FuncFormatter(lambda x, pos: '%g' % x)
green = '#087867'
orange = '#b95113'


def pair(space=.30):
    return plt.subplots(1,2,figsize=(11.5,4.9),gridspec_kw={'wspace':space})


def legend(fig,ax,n):
    fig.legend(*ax.get_legend_handles_labels(), loc='lower center',bbox_to_anchor=(.5,.97),
               ncol=n,frameon=False, handletextpad=.45,columnspacing=1.3,fontsize=16)


def axes(ax, title, xlabel, ylabel, log=False, logy=False):
    ax.set_title(title,loc='left',pad=8)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    for axis, flag in [(ax.xaxis,log),(ax.yaxis,logy)]:
        if flag:
            axis.set_major_formatter(plain)
            axis.set_minor_formatter(NullFormatter())
    style(ax,minor_x=not log,minor_y=not logy)


def validation():
    fig,(a,b)=pair()
    loo=np.genfromtxt(MAP/'leaveOneOut.csv',delimiter=',',names=True)
    a.plot([0,.5],[0,.5],lw=1,c='k')
    a.scatter(loo['Dmax'],loo['predicted'],s=42,edgecolors='0.5',facecolors='none',label='Leave-one-out')
    b.axhline(0,lw=1,color='k')
    for mask,mark,col,label in [(valid&~independent,'s',BLUE,'Development check (13)'),
                                 (independent,'^',orange,'Independent test (15)')]:
        p,lo,hi=predictions(X[mask])
        a.scatter(D[mask],p,c=col,s=42,marker=mark,label=label)
        b.errorbar(D[mask],p-D[mask],yerr=[p-lo,hi-p],fmt=mark,color=col,ms=6,capsize=2,lw=1.2)
    a.set(xlim=(0,.5),ylim=(0,.5))
    a.set_aspect('equal')
    b.set(xlim=(0,.5),ylim=(-.066,.066))
    for ax,y,title in [(a,r'Predicted $D_{\max}$','(a)'),(b,'Prediction minus simulation','(b)')]:
        axes(ax,title,r'Simulated $D_{\max}$',y)
    legend(fig,a,3)
    save(fig,'surrogateTest.pdf')


def duration():
    t=np.geomspace(.1,10,401)
    levels=[.1,.2,.3]
    colors=[BLUE,orange,green,'#872b72']
    styles=['-','--','-.',':']
    f,axs=pair()
    g,bxs=pair()
    for j,h in enumerate([.1,1.]):
        a,b=axs[j],bxs[j]
        for c,col,ls in zip([.1,.2,.3,.4],colors,styles):
            m,l,u=predictions(line(c,h,t))
            k=np.maximum.accumulate(m)<=.4
            a.fill_between(t[k],l[k],u[k],color=col,alpha=.12,lw=0)
            a.semilogx(t[k],m[k],ls=ls,c=col,lw=2.2,label=r'$Ca_E=%g$'%c)
        _,d=pulse.load(['pulseA','pulseB'][j])
        a.plot([1.25,3][j],max(d),'D',mfc='white',mec='k',mew=1.7,ms=8,label='Verification')
        a.set(xlim=(.1,10),ylim=(0,.48))
        title=r'(%s)  $\mathit{Oh}=%g$'%('ab'[j],h)
        axes(a,title,r'Pulse duration $t_p/t_{ic}$',r'Peak deformation $D_{\max}$',True)
        c=np.linspace(.05,.5,151)
        grid=np.stack(np.broadcast_arrays(c[:,None],h,.1,t),axis=-1)
        m,l,u=predictions(grid.reshape(-1,4)).reshape(3,len(c),len(t))
        # The envelope selects the first crossing of each level.
        m,l,u=[np.maximum.accumulate(v,axis=1) for v in (m,l,u)]
        b.contourf(t,c,m,levels=[.4,1e9],colors=['.91'])
        for ds,col,ls in zip(levels,colors,styles):
            b.contourf(t,c,np.minimum(u-ds,ds-l),levels=[0,1e9],colors=[col],alpha=.16)
            b.contour(t,c,m,levels=[ds],colors=[col],linestyles=[ls],linewidths=2.2)
            b.plot([],[],ls=ls,color=col,label=r'$D_s=%g$'%ds)
        b.axhline(.204,color='0.35',ls=':',label='Static threshold')
        b.set(xscale='log',xlim=(.1,10),ylim=(.05,.5))
        axes(b,title,r'Pulse duration $t_p/t_{ic}$',r'Pulse strength $Ca_E$',True)
    legend(f,axs[0],5)
    legend(g,bxs[0],4)
    save(f,'peakAgainstPulse.pdf')
    save(g,'deformationLimits.pdf')


def scaling():
    f,(a,b)=pair()
    c,h,t,d=impulse.load()
    ratio=d/(c*t)
    avg=ratio[h<.2].mean()
    for start,end,col,marker,label in impulse.BANDS:
        k=(h>=start)&(h<end)
        kw=dict(marker=marker,ms=7,mfc='none',mec=col,mew=1.5,ls='none')
        a.loglog(c[k]*t[k],d[k],label=label,**kw)
        b.semilogx(h[k],ratio[k],**kw)
    x=np.array([.008,.55])
    a.loglog(x,x*avg,'k-',lw=1.5)
    a.loglog(x,x*9*w/16,'k--',lw=1.5)
    b.axhline(9*w/16,color='k',ls='--',lw=1.3)
    b.text(.22,1.26,'Inviscid limit',fontsize=15)
    for start,end in [(.05,.1),(.1,.2),(.2,.6),(.6,1.5),(1.5,3.)]:
        b.plot([start,end],[ratio[(h>=start)&(h<end)].mean()]*2,color='k',lw=2)
    a.set(xlim=(.008,5),ylim=(.002,.7))
    b.set(xlim=(.04,4),ylim=(0,1.42))
    axes(a,'(a)',r'Impulse $Ca_E\,t_p/t_{ic}$',r'Peak deformation $D_{\max}$',True,True)
    axes(b,'(b)',r'Ohnesorge number $\mathit{Oh}$',r'$D_{\max}/(Ca_E\,t_p/t_{ic})$',True)
    legend(f,a,4)
    save(f,'impulseScaling.pdf')


def models():
    fig,(a,b)=pair()
    tau=limits.tau(oh,lam)
    m=np.array([matched_peak(t,p) for t,p in zip(T,tau)])*9*ca/16
    for k,color,marker,label in [(oh<.2,BLUE,'o',r'$\mathit{Oh}<0.2$'),
            ((oh>=.2)&(oh<=1.5),green,'s',r'$0.2\leq\mathit{Oh}\leq1.5$'),
            (oh>1.5,orange,'^',r'$\mathit{Oh}>1.5$')]:
        k=k&inside&(D>=.01)
        kw=dict(marker=marker,s=52,edgecolors=color,facecolors='none',linewidths=1.5,label=label)
        a.scatter(D[k],m[k],**kw)
        b.scatter(T[k],m[k]/D[k],**kw)
    a.plot([0,.46],[0,.46],'k-',lw=1)
    a.set(xlim=(0,.46),ylim=(0,.46))
    a.set_aspect('equal')
    b.axhline(1,color='k',lw=1)
    b.set(xscale='log',xlim=(.1,11),ylim=(0,1.65))
    axes(a,'(a)',r'Simulated $D_{\max}$',r'Damped model $D_{\max}$')
    axes(b,'(b)',r'Pulse duration $t_p/t_{ic}$',r'Damped model / simulation',True)
    legend(fig,a,3)
    save(fig,'damping.pdf')


def radii():
    fig,(a,b)=pair()
    for tp,col,dash in list(size.PULSES)+[(None,MAGENTA,(1.5,2))]:
        r,(m,l,u)=size_curve(tp)
        k=m<=.4
        label=r'$%g$ ms'%(tp*1e3) if tp else r'$10\,t_{ic}$'
        a.fill_between(1e6*r[k],l[k],u[k],color=col,alpha=.13,lw=0)
        a.semilogx(1e6*r[k],m[k],color=col,lw=2.2,label=label,**({'dashes':dash} if dash else {}))
        if tp in (.0003,.001):
            i=m.argmax()
            a.plot(1e6*r[i],m[i],marker='o',ms=7,mfc='white',mec=col,mew=1.6)
            a.plot(1e6*radius_prediction(tp),.008,marker='^',ms=8,color=col)
    a.set(xlim=(64,645),ylim=(0,.46))
    a.set_xticks([100,200,400])
    a.legend(frameon=False,loc='upper left',fontsize=15)
    axes(a,'(a)  $E=1000$ kV/m',r'Drop radius $a$ ($\mu$m)',r'Peak deformation $D_{\max}$',True)
    for field,col,dash in size.FIELDS:
        r,(v,late,early)=size_limit(field)
        b.fill_between(1e6*r,1e3*early,1e3*late,color=col,alpha=.12,lw=0)
        b.loglog(1e6*r,1e3*v,color=col,lw=2.2,label=r'$%g$ kV/m'%(field/1e3),**({'dashes':dash} if dash else {}))
        i=np.nanargmin(v)
        b.plot(1e6*r[i],1e3*v[i],marker='o',ms=7,mfc='white',mec=col,mew=1.6)
    b.set(xlim=(80,1300),ylim=(.1,12))
    b.set_xticks([100,200,400,800])
    b.legend(frameon=False,loc='lower right',fontsize=15)
    axes(b,r'(b)  $D_s=0.2$',r'Drop radius $a$ ($\mu$m)',r'Limiting duration (ms)',True,True)
    save(fig,'dropSize.pdf')


def response():
    # Reuse the archived outlines. Add switch-off and peak markers to the time traces.
    def mark(fig,name):
        for ax,case in zip(fig.axes[::7],pulse.CASES):
            run,tp=case[:2]
            t,d=pulse.load(run)
            ax.axvline(tp,color='.25',ls='--',lw=1)
            ax.plot(t[d.argmax()],max(d),'D',color=orange,ms=7,zorder=5)
        save(fig,name)
    pulse.save=mark
    pulse.main()


if __name__=='__main__':
    response()
    validation()
    duration()
    scaling()
    models()
    radii()

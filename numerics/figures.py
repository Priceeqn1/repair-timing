"""Full five-locus model for the three results figures. Run python figures.py.
All times are in units of 1/rho_0. Counts are deterministic, per 10,000 cells.
"""
from pathlib import Path
from math import comb, expm1
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

out=Path(__file__).resolve().parent
n,U,T,eps=5,.01,20.,.5
k=np.arange(n+1)
r,g=.8**k,1.3**k
M=np.array([[comb(n-j,i-j)*U**(i-j)*(1-U)**(n-i) if i>=j else 0. for i in k] for j in k])
np.testing.assert_allclose(M.sum(axis=1),1.)
D=np.diag(k[1:],1)-np.diag(k)
def solve(s,rate=.1,method='DOP853',trace=False):
    """Pulse of area 1. Variables are frequencies and integrals for both routes."""
    y=np.zeros(n+3)
    y[0]=1.
    end=min(T,s+1/rate)
    assert s>=-1e-12 and abs((end-s)*rate-1)<1e-10
    times=np.linspace(0,T,801)
    path=np.full((len(times),n+3),np.nan)
    for left,right,nu in [(0,s,0.),(s,end,rate),(end,T,0.)]:
        if right<=left: continue
        def rhs(t,y):
            f=y[:n+1]
            births=eps*(g@f)/(r@f)*r*f
            return np.r_[births@M-eps*g*f+nu*(D@f),births[:2]*M[:2,2]]
        sol=solve_ivp(rhs,(left,right),y,method=method,rtol=1e-12,atol=1e-15,dense_output=trace)
        assert sol.success
        y=sol.y[:,-1]
        assert abs(y[:-2].sum()-1)<1e-11 and min(y)>=-1e-12
        if trace:
            use=(times>=left)&(times<=right)
            path[use]=sol.sol(times[use]).T
    if trace:
        assert np.isfinite(path).all()
        return np.column_stack([times,10000*path[:,1],10000*path[:,2],10000*path[:,-2:].sum(axis=1)])
    return 10000*np.array([y[2],y[-2:].sum(),y[-2],y[-1]])

def calculate():
    starts=np.linspace(0,10,201)
    Y=np.array([solve(s) for s in starts])
    anchor=Y[[0,100,200]]
    np.testing.assert_allclose(anchor,[solve(s,method='Radau') for s in (0,5,10)],rtol=1e-9)
    np.testing.assert_allclose(anchor[:,:2],[[36.53,304.83],[33.26,296.41],[21.82,304.79]],rtol=0,atol=.005)
    print('Early, centered, late (census, births, direct, sequential)',anchor)
    def save(name,data,header):
        np.savetxt(out/name,data,delimiter=',',fmt='%.12g',header=header,comments='')
    save('placement.csv',np.c_[starts,Y],'start,census,births,direct,sequential')
    A,B=(solve(s,trace=True) for s in [5,10])
    np.testing.assert_allclose(np.array([A[-1,2:],B[-1,2:]]),anchor[1:,:2])
    save('trajectories.csv',np.c_[A,B[:,1:]],'time,center_one,center_two,center_births,late_one,late_two,late_births')
    a=eps*(g[1]-r[1])
    c=brentq(lambda t:a*(T-2*t)-expm1(a*t),0,T/2)
    p=a/expm1(a*c)
    rows=[]
    for H in np.linspace(.05,.25,101):
        h=min(H,p)
        C=solve((T-1/h)/2,h)
        L=solve(T-1/H,H)
        rows.append([H,h,*C[:2],*L[:2],*(100*(L[:2]/C[:2]-1))])
    X=np.array(rows)
    print('Optimal uncapped height',p,'cap checks',X[[10,25,75]])
    np.testing.assert_allclose(X[[10,75],4]/X[[10,75],2],[.7893,.4776],rtol=0,atol=.00005)
    np.testing.assert_allclose(X[[10,75],3]/X[[10,75],5],[.9890,.9417],rtol=0,atol=.00005)
    save('caps.csv',X,'cap,center_rate,center_census,center_births,late_census,late_births,census_pct_change,births_pct_change')

def plot():
    mpl.rcParams.update({'axes.linewidth':1.8,'xtick.major.width':1.8,'ytick.major.width':1.8,'lines.markeredgewidth':1.8,'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':10,
        'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
        'axes.edgecolor':'#9baab4','axes.labelcolor':'black','xtick.color':'black',
        'ytick.color':'black','axes.titlecolor':'black','axes.titleweight':'bold',
        'axes.titlesize':11,'xtick.major.size':0,'ytick.major.size':0})
    colors=['#006c79','#ad4514']
    def load(name): return np.loadtxt(out/(name+'.csv'),delimiter=',',skiprows=1).T
    def frame(titles,axis_label):
        fig,ax=plt.subplots(1,2,figsize=(8.8,3.13))
        fig.subplots_adjust(left=.06,right=.975,top=.84,bottom=.245,wspace=.225)
        for a,title in zip(ax,titles):
            a.set_title(title,loc='left',pad=10)
            a.grid(axis='y',color='#dee4e8',lw=1.8)
            a.set_axisbelow(True)
            a.tick_params(pad=5)
        fig.text(.52,.035,axis_label,ha='center',color='black',fontsize=10.5)
        return fig,ax
    def save(fig,name):
        fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None})
        plt.close(fig)
    x,y,z,d,s=load('placement')
    f,axes=frame(['A   Cells with two lesions at sampling','B   Births into the two-lesion class'],'Start time of the 10-unit repair pulse')
    for i,(a,v,c) in enumerate(zip(axes,[y,z],colors)):
        a.set_xlim(-.38,10.38)
        a.set_xticks([0,2.5,5,7.5,10],['0\nEarly','2.5','5\nCentered','7.5','10\nLate'])
        a.set_yticks(([20,25,30,35,40],[296,298,300,302,304,306])[i])
        a.set_ylim(((18.7,41.2),(294.2,307.5))[i])
        a.axvline(5,c='#9eacb7',ls='--',lw=1.8)
        a.plot(x,v,c=c,lw=2.4)
        for j,align in zip([0,100,200],['left','center','right']):
            a.scatter(x[j],v[j],s=45,c=c,edgecolor='white',linewidths=1.8,zorder=3)
            a.annotate(f'{v[j]:.1f}',(x[j],v[j]),xytext=(0,-16 if j==100 and i else 8),textcoords='offset points',ha=align,weight='bold',color='black',bbox=dict(fc='white',ec='none',pad=.1))
    save(f,'placement')
    t,a1,a2,ab,b1,b2,bb=load('trajectories')
    f,axes=frame(['A   Difference in cells with two lesions','B   Difference in births up to time t'],'Time since the start of observation')
    for a,v,c in zip(axes,[b2-a2,bb-ab],colors):
        a.set_xticks([0,5,10,15,20])
        a.set_xlim(0,20.4)
        a.set_yticks([-10,-5,0,5,10,15])
        a.set_ylim(-13,19.2)
        for u in (5,10,15):a.axvline(u,c='#abb8c3',lw=1.8,ls='--')
        a.axhline(0,c='#738399',lw=1.8)
        a.plot(t,v,c=c,lw=2.4)
        a.scatter(20,v[-1],s=45,c=c,edgecolor='white',linewidths=1.8,zorder=3)
        a.annotate(f'{v[-1]:+.1f}'.replace('-', '−'),(20,v[-1]),xytext=((-20,-3) if v[-1]<0 else (-9,-12)),textcoords='offset points',ha='right',weight='bold',color='black')
    save(f,'trajectories')
    H,h,C,E,L,F,cp,bp=load('caps')
    f,axes=frame(['A   Change in cells at sampling (%)','B   Change in cumulative births (%)'],'Maximum additional repair rate per damaged locus')
    for i,(a,v,c) in enumerate(zip(axes,[cp,bp],colors)):
        a.set_xlim(.05,.25)
        a.set_ylim(((-65,4),(-.55,9))[i])
        a.set_xticks([.05,.10,.15,.20,.25])
        a.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
        a.axvline(h[-1],c='#586878',lw=1.8,ls='--')
        a.axhline(0,c='#738399',lw=1.8)
        a.plot(H,v,c=c,lw=2.4)
        for j in (10,25,75):
            a.scatter(H[j],v[j],s=43,c=c,edgecolor='white',linewidths=1.8,zorder=3)
            a.annotate(f'{v[j]:+.1f}'.replace('-', '−'),(H[j],v[j]),xytext=(2 if j==10 else 6,7 if not i else -14),textcoords='offset points',ha='left',weight='bold',color='black')
    save(f,'caps')

if __name__=='__main__':
    calculate()
    plot()

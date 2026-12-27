"""Figure SM2. The endpoint U=0 is a limit. Positive inputs use the full equations."""
from pathlib import Path
from math import comb, expm1
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

out = Path(__file__).resolve().parent
n, T, eps = 5, 20., .5
k = np.arange(n+1)
regimes = [(.80,1.30), (.95,1.05)]
def limit(rho, gamma, ell):
    h, d = 1/ell, (T-ell)/2
    a = eps*(gamma-rho)
    b = a+h
    def G(c,t): return -expm1(-c*t)/c
    def F(c,t): return (t-G(c,t))/c
    late = F(a,2*d)+F(b,ell)+G(a,2*d)*G(b,ell)
    gap = h*G(b,ell)*G(a,d)**2
    return 100*gap/(T/(2*eps*rho)+late-gap)

def solve(U,rho,gamma,ell,late,method="DOP853"):
    """Scale the two accumulated birth counts by U^2 for conditioning."""
    r,g = rho**k, gamma**k
    M = np.array([[comb(n-j,i-j)*U**(i-j)*(1-U)**(n-i) if i>=j else 0
                   for i in k] for j in k])
    np.testing.assert_allclose(M.sum(axis=1),1.)
    y = np.zeros(n+3)
    y[0] = 1.
    start = (T-ell)/(1 if late else 2)
    for length,h in [(start,0.),(ell,1/ell),(T-start-ell,0.)]:
        if length == 0: continue
        def rhs(t,y):
            f = y[:n+1]
            births = eps*(g@f)/(r@f)*r*f
            df = births@M-eps*g*f
            v = h*k[1:]*f[1:]
            df[:-1] += v
            df[1:] -= v
            return np.r_[df,births[:2]*M[:2,2]/U**2]
        sol = solve_ivp(rhs,(0,length),y,method=method,atol=1e-15,rtol=1e-11)
        assert sol.success
        y = sol.y[:,-1]
        assert abs(y[:n+1].sum()-1)<1.e-10 and y.min()>-1.e-12
    return 10000*np.array([y[2],sum(y[-2:])*U**2,y[-2]*U**2,y[-1]*U**2])

def calculate():
    data=[]
    expected={(1,10):(2.82,6.83),(5,10):(2.53,2.24),(1,5):(5.73,14.43),(5,5):(5.22,2.83)}
    for ell in (10,5):
        for j,(rho,gamma) in enumerate(regimes):
            data.append([0,ell,rho,gamma,limit(rho,gamma,ell)]+[0]*8)
            for i in range(1,101):
                U=i/2000
                pair=np.array([solve(U,rho,gamma,ell,l) for l in [False,True]])
                value=100*(pair[1,1]/pair[0,1]-1)
                if i in (20,100):
                    np.testing.assert_allclose(pair,[solve(U,rho,gamma,ell,l,"Radau")
                         for l in [False,True]],rtol=1e-8)
                    lower=expected[(i//20,ell)][j]
                    assert lower<value<lower+.01
                    print(ell,U,rho,gamma,value,pair[:,1],flush=True)
                data.append([U,ell,rho,gamma,value,*pair.flatten()])
    np.savetxt(out/'selection.csv',data,delimiter=',',fmt='%.12g',comments='',
               header='U,duration,rho,gamma,late_excess_pct,'+','.join(
                 s+'_'+q for s in ('center','late') for q in ('census','births','direct','sequential')))

def plot():
    data=np.loadtxt(out/'selection.csv',skiprows=1,delimiter=',')
    mpl.rcParams.update({'axes.linewidth':1.8,'xtick.major.width':1.8,'ytick.major.width':1.8,'lines.markeredgewidth':1.8,'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':10,
        'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
        'axes.edgecolor':'#9baab4','axes.labelcolor':'black','xtick.color':'black',
        'ytick.color':'black','axes.titlecolor':'black','axes.titleweight':'bold',
        'axes.titlesize':11,'xtick.major.size':0,'ytick.major.size':0})
    fig,axes=plt.subplots(1,2,figsize=(8.8,3.65))
    fig.subplots_adjust(left=.09,right=.974,top=.77,bottom=.195,wspace=.18)
    for j,ax in enumerate(axes):
        ell=(10,5)[j]
        ax.set_title(('A   10-unit pulse, rate 0.1','B   5-unit pulse, rate 0.2')[j],loc='left',pad=9)
        ax.set_xlim(-.001,.052)
        ax.set_xticks(np.arange(6)*.01,['0','.01','.02','.03','.04','.05'])
        ax.set_ylim(0,[8.6,18.4][j])
        ax.set_yticks(np.arange(0,9,2)*(j+1))
        ax.grid(axis='y',color='#d9e1e6',lw=1.8)
        ax.set_axisbelow(True)
        for i,(rho,gamma) in enumerate(regimes):
            s=data[(data[:,1]==ell)&(data[:,2]==rho)]
            x,y=s[:,0],s[:,4]
            color=['#553b88','#006f77'][i]
            ax.plot(x,y,ls=['--','-'][i],lw=2.3,color=color,label=['Stronger selection','Weaker selection'][i])
            ax.scatter(x[[20,100]],y[[20,100]],c=color,marker=['s','o'][i],edgecolors='white',linewidth=1.8,s=43,zorder=4)
            ax.scatter(x[0],y[0],facecolors='white',edgecolors=color,linewidths=1.8,s=30,zorder=4,clip_on=False)
            for m in [20,100]:
                above= (m==20 and i==1) or (m==100 and i==0)
                ax.annotate(f'{y[m]:.1f}%',(x[m],y[m]),xytext=(0 if m==20 else -4,8 if above else -16),
                    ha='center' if m==20 else 'right',textcoords='offset points',fontsize=9.5,color='black',
                    weight='bold',bbox=dict(fc='white',ec='none',pad=.3))
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=2,frameon=False,handlelength=3)
    fig.text(.51,.035,'Damage probability per intact locus per birth (U)',ha='center',color='black',fontsize=10.5)
    fig.text(.014,.48,'Excess births under late repair (%)',va='center',rotation=90,color='black',fontsize=10)
    fig.savefig(out/'selection.pdf',metadata={'CreationDate':None})
    plt.close(fig)
if __name__=='__main__':
    calculate()
    plot()

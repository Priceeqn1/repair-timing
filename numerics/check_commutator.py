import numpy as np
from scipy.special import comb
from scipy.integrate import solve_ivp
n,eps,zr,zg,U,nub=5,0.5,0.8,1.3,0.05,0.02
k=np.arange(n+1); r=zr**k; g=zg**k
M=np.array([[comb(n-j,kk-j)*U**(kk-j)*(1-U)**(n-kk) if kk>=j else 0 for kk in range(n+1)] for j in range(n+1)])
def D(f):
    d=-k*f; d[:-1]+=k[1:]*f[1:]; return d
def Bop(f): return (r*f)@M
def Rf(f): return eps*(g@f)/(r@f)
def A(f): return Rf(f)*Bop(f)-eps*g*f+nub*D(f)
def jac(F,f,v,h=1e-6): return (F(f+h*v)-F(f-h*v))/(2*h)
rng=np.random.default_rng(1)
for f in [np.eye(n+1)[0], rng.dirichlet(np.ones(n+1))]:
    br_fd=D(A(f))-jac(A,f,D(f))
    # formula: R[D,Bop]f - eps[D,death]f - (gradR.Df) Bop f
    comm_B=D(Bop(f))-Bop(D(f)); comm_d=D(g*f)-g*D(f)
    gR=jac(Rf,f,D(f))
    br=Rf(f)*comm_B-eps*comm_d-gR*Bop(f)
    print(np.max(abs(br-br_fd)))
    # gradR.Df closed form via PGF: R[(1-zg)P'(zg)/P(zg)-(1-zr)P'(zr)/P(zr)]
    P=lambda x:(f*x**k).sum(); dP=lambda x:(k*f*x**np.maximum(k-1,0)).sum()
    print('gR',gR, Rf(f)*((1-zg)*dP(zg)/P(zg)-(1-zr)*dP(zr)/P(zr)))
e0=np.eye(n+1)[0]; b=M[0]
print('B(e0) vs eps Db', np.max(abs(D(A(e0))-jac(A,e0,D(e0)) - eps*D(b))))
# phase swap test at random state
f=rng.dirichlet(np.ones(n+1)); h1,h2=0.1,0.6
def flow(f,h,t): return solve_ivp(lambda _,y:A(y)+h*D(y),(0,t),f,rtol=1e-13,atol=1e-15).y[:,-1]
br=D(A(f))-jac(A,f,D(f))
for s in [0.1,0.05,0.025]:
    t=s
    diff=flow(flow(f,h1,s),h2,t)-flow(flow(f,h2,t),h1,s)
    print(s, np.max(abs(diff/(s*t)-(h2-h1)*br)))
# U=0, non-neutral: is bracket zero somewhere other than e0?
U=0.0
M=np.eye(n+1)
for f in [rng.dirichlet(np.ones(n+1)) for _ in range(3)]:
    print('U=0 bracket norm', np.linalg.norm(D(A(f))-jac(A,f,D(f))))
nub=0.0
f=np.eye(n+1)[1]
print('B(e1)',D(A(f))-jac(A,f,D(f)), 'pred c=',eps*(1-zg/zr))
s=t=0.02
d=flow(flow(f,0.0,s),1.0,t)-flow(flow(f,1.0,t),0.0,s)
print('late-minus-early /st', d/(s*t))

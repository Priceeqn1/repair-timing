import sympy as sp
n=4
s,U,nu,eps,zr,zg=sp.symbols('s U nu eps zr zg',positive=True)
f=sp.symbols('f0:%d'%(n+1))
r=[zr**i for i in range(n+1)]; g=[zg**i for i in range(n+1)]
M=lambda j,k: sp.binomial(n-j,k-j)*U**(k-j)*(1-U)**(n-k) if k>=j else 0
R=sp.Symbol('R')
fdot=[R*sum(r[j]*M(j,k)*f[j] for j in range(k+1))-eps*g[k]*f[k]+((k+1)*nu*f[k+1] if k<n else 0)-k*nu*f[k] for k in range(n+1)]
lhs=sum(fdot[k]*s**k for k in range(n+1))
P=lambda x: sum(f[k]*x**k for k in range(n+1))
rhs=nu*(1-s)*sp.diff(P(s),s)+R*(1-U+U*s)**n*P(zr*s/(1-U+U*s))-eps*P(zg*s)
transport_residual = sp.simplify(sp.expand(lhs-rhs))
print(transport_residual)
assert transport_residual == 0
# feedback
feedback_residual = sp.simplify(eps*sum(g[k]*f[k] for k in range(n+1))/sum(r[k]*f[k] for k in range(n+1)) - eps*P(zg)/P(zr))
print(feedback_residual)
assert feedback_residual == 0

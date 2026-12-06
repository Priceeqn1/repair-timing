import sympy as sp
s,U,zr=sp.symbols('s U z',positive=True); n=5
c=sp.symbols('c0:6'); X=sum(c[i]*s**i for i in range(6))
m=1-U+U*s; phi=zr*s/m
B=lambda F: m**n*F.subs(s,phi)
lhs=(1-s)*sp.diff(B(X),s)-B((1-s)*sp.diff(X,s))
dX=sp.diff(X,s)
rhs=n*U*(1-s)*m**(n-1)*X.subs(s,phi)+m**(n-2)*(zr*(1-U+U*s**2)-m**2)*dX.subs(s,phi)
residual = sp.simplify(sp.expand(sp.together(lhs-rhs)))
print(residual)
assert residual == 0

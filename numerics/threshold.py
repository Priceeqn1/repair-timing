"""Evaluate the sufficient small-input bound in Supplement SM6.2 for Figure 1."""
from math import comb
import numpy as np
from scipy.linalg import expm

n, T, eps, H, upper = 5, 20., .5, .1, .01
k = np.arange(n+1)
r, g = .8**k, 1.3**k
A = np.array([[comb(i,j)*r[j] if j<=i else 0 for j in k] for i in k])
L = np.r_[T, np.minimum(T, 1/(eps*(g-r)[1:]))]
X = np.ones(n+1)
for i in k[1:]:
    X[i] = L[i]*eps*(A[i,:i]@X[:i])
M = X+1
DR = eps/r[n]*sum(comb(n,i)*upper**(i-1)*(g[i]-r[i])*M[i] for i in k[1:])
D = DR+eps*(n-k)
F = D*(A@M)+(n-k)*H*np.r_[M[1:],0]
C = np.zeros(n+1)
for i in k:
    C[i] = L[i]*(F[i]+eps*A[i,:i]@C[:i])
CE = T*(D[2]*(M[0]+2*r[1]*M[1])+eps*(C[0]+2*r[1]*C[1]))

def evolution(t, h):
    W = np.zeros((n+2,n+2))
    W[:-1,:-1] = eps*A-np.diag(eps*g+h*k)
    W[-1,:2] = [eps,2*eps*r[1]]
    return expm(t*W)

center = evolution(5,0)@evolution(10,H)@evolution(5,0)[:,0]
late = evolution(10,H)@evolution(10,0)[:,0]
terms = np.r_[upper,1/(1+C.max()),(late[-1]-center[-1])/(2*CE),
              (center-late)[1:-1]/(2*C[1:])]
print("Sufficient upper threshold for Figure 1:", min(terms))
assert 1.405e-5 < min(terms) < 1.415e-5

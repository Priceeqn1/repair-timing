"""Taylor coefficients of the unnormalized count directly from the population equations (1)-(4).

Each power of U and each lesion in a monomial carry one unit of weight.
We work modulo weight > 4, with f_0 eliminated using total mass. This is
an independent calculation. The matrix is assembled from binomial offspring
probabilities, not the scaled y-equations or the six-state sensitivity system.

All model inputs must be integers, exact strings,
or Fraction objects. No binary floating-point inputs are used.
"""
from fractions import Fraction as Q
from math import comb
ORDER = 4


class Poly(dict):
    """Sparse, truncated polynomial. A key lists variable indices with repetition.

    Index 0 is U, indices j >= 1 are f_j. A tuple () is the constant monomial.
    """
    def __init__(self, value=0):
        super().__init__()
        if isinstance(value, dict):
            self.update({k: Q(v) for k, v in value.items() if v and weight(k) <= ORDER})
        elif value:
            self[()] = Q(value)

    def __add__(self, other):
        result = Poly(self)
        for k, v in Poly(other).items():
            result[k] = result.get(k, 0) + v
        return Poly(result)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = {}
        other = Poly(other)
        for i, a in self.items():
            for j, b in other.items():
                if weight(i) + weight(j) <= ORDER:
                    k = tuple(sorted(i + j))
                    result[k] = result.get(k, 0) + a*b
        return Poly(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ValueError("negative power")
        p = Poly(1)
        for _ in range(n):
            p = p*self
        return p


def weight(key):
    return sum(max(1, i) for i in key)


def monomials(last_class, key=()):
    yield key
    for j in range(key[-1] if key else 0, last_class+1):
        new = key + (j,)
        if weight(new) <= ORDER:
            yield from monomials(last_class, new)


def matrix(n, rho, gamma, eps, nu, basis):
    m = min(n, ORDER)
    U = Poly({(0,): 1})
    f = [Poly({(j,): 1}) for j in range(m+1)]
    f[0] = 1 - sum(f[1:])
    r = [rho**j for j in range(m+1)]
    g = [gamma**j for j in range(m+1)]
    mean_r = sum(r[j]*f[j] for j in range(m+1))
    mean_g = sum(g[j]*f[j] for j in range(m+1))
    recip = sum((1-mean_r)**i for i in range(ORDER+1))
    if mean_r*recip != Poly(1):
        raise ArithmeticError("feedback inversion failed")
    R = eps*mean_g*recip

    def flow(j, k):
        prob = comb(n-j, k-j)*U**(k-j)*(1-U)**(n-k)
        return R*r[j]*prob*f[j]

    rhs = [Poly()]  # U is constant
    for k in range(1, m+1):
        fk = sum(flow(j, k) for j in range(k+1)) - (eps*g[k]+k*nu)*f[k]
        if k < m:
            fk += (k+1)*nu*f[k+1]
        if any(weight(key) < k for key in fk):
            raise ArithmeticError("weight decreased")
        rhs.append(fk)
    # Differentiate each basis monomial by the product rule.
    rows = []
    for key in basis:
        derivative = Poly()
        for pos, j in enumerate(key):
            derivative += Poly({key[:pos]+key[pos+1:]: 1})*rhs[j]
        rows.append(derivative)
    rows.append(flow(0, 2) + flow(1, 2))
    return [[p.get(k, Q(0)) for k in basis] + [Q(0)] for p in rows]



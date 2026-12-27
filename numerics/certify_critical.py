"""Rational certificate for the exceptional n=3 example. Python standard library only.

Uses population.py. All finite expressions below are exact. A matrix norm bound
accounts for replacing exponentials by Taylor polynomials of degree 1500.
"""
from fractions import Fraction as Q
from math import factorial, lcm
from population import matrix, monomials

DEGREE = 1500


def require(test):
    if not test:
        raise ArithmeticError("certificate failed")


def product(A, B):
    """Matrix product over the integers, skipping zero entries."""
    C = [[0]*len(B[0]) for _ in A]
    for i, row in enumerate(A):
        for j, a in enumerate(row):
            if a:
                for k, b in enumerate(B[j]):
                    if b:
                        C[i][k] += a*b
    return C


def commutator(P, M):
    return [[x-y for x, y in zip(u, v)]
            for u, v in zip(product(P, M), product(M, P))]


def scale(M):
    denominator = lcm(*(val.denominator for row in M for val in row))
    return [[int(val*denominator) for val in row] for row in M], denominator


def polynomial(M, t):
    """Exact numerator and denominator of sum from k=0 to N of (tM)^k/k!."""
    A, D = scale(M)
    A = [[t*x for x in row] for row in A]
    n = len(A)
    P = [[int(i == j) for j in range(n)] for i in range(n)]
    den = 1
    # Horner iteration P <- I + (tM/k) P, maintaining a common denominator.
    for k in range(DEGREE, 0, -1):
        P = product(A, P)
        den *= k*D
        for i in range(n):
            P[i][i] += den
    return P, den


def bounds():
    basis = list(monomials(3))
    require(len(basis) == 25)
    M, N = [matrix(3, Q(4,5), Q(6,5), Q(1,2), rate, basis)
            for rate in [Q(0), Q(1,10)]]
    require(max(sum(abs(x) for x in row) for row in M+N) < 25)
    # Thus ||5M||, ||10N|| < 250. Exponentials and partial sums have norm
    # < 3^250. Successive omitted terms are bounded geometrically, ratio < 1/2.
    tail = Q(2*250**(DEGREE+1), factorial(DEGREE+1))
    # Up to four products per derivative, three exponential factors per product.
    err = 12 * 25**2 * 3**500 * tail
    require(err < Q(1,10**270))
    A, DA = polynomial(M, 5)
    B, DB = polynomial(N, 10)
    m, dm = scale(M)
    # Final output row for the count, pure-U column for each Taylor coefficient.
    checked = {}
    for order, power in [(1, 4), (2, 2)]:
        B = commutator(B, m)
        DB *= dm
        col = [[row[basis.index((0,)*power)]] for row in A]
        value = product([A[-1]], product(B, col))[0][0]
        exact_polynomial = Q(value, DA**2*DB)
        checked[power, order] = (exact_polynomial-err, exact_polynomial+err)
    return checked


def report(label, pair, lower, upper):
    require(Q(lower) < pair[0] <= pair[1] < Q(upper))
    print(lower, '<', label, '<', upper)


if __name__ == '__main__':
    data = bounds()
    q0, q1 = data[2, 2]
    p0, p1 = data[4, 1]
    print("n=3, rho=4/5, gamma=6/5, eps=1/2, background=0, T=20, H=1/10, B=1")
    print("Strict cap follows from exp(1) < 3. The analytic identity gives c1=0.")
    report("E2''(5)", (q0,q1), '0.27965104182', '0.27965104183')
    report("E4'(5)", (p0,p1), '4.94480682488', '4.94480682489')
    require(min(q0,p0) > 0)
    report("coefficient of U^2 in the optimal start", (-p1/q0,-p0/q1),
           '-17.68206116','-17.68206115')
    report("coefficient of U^6 in the cost of centering", (p0**2/(2*q1),p1**2/(2*q0)),
           '43.71718834','43.71718835')
    print("All rational enclosures passed.")

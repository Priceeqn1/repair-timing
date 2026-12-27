"""Taylor coefficients of the unnormalized count directly from the population equations (1)-(4).

Each power of U and each lesion in a monomial carry one unit of weight.
We work modulo weight > 4, with f_0 eliminated using total mass. This is
an independent calculation. The matrix is assembled from binomial offspring
probabilities, not the scaled y-equations or the six-state sensitivity system.

Requires python-flint 0.9.0. All model inputs must be integers, exact strings,
or Fraction objects. No binary floating-point inputs are used.
"""
from fractions import Fraction as Q
from math import comb
from flint import arb, arb_mat, ctx

ctx.prec = 224
from population import matrix, monomials, ORDER


def ball(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator


def as_ball_matrix(*args):
    return arb_mat([[ball(x) for x in row] for row in matrix(*args)])


def coefficients(n, rho, gamma, T=20, budget=1, H='1/10', eps='1/2', background=0):
    if not isinstance(n, int) or n < 2:
        raise ValueError("at least two loci required")
    vals = (rho, gamma, T, budget, H, eps, background)
    if any(isinstance(v, float) for v in vals):
        raise TypeError("use exact inputs")
    r, g, T, budget, H, eps, bg = map(Q, vals)
    if not (0 < r < 1 < g and 0 < budget < H*T and H > 0 and eps > 0 and bg >= 0):
        raise ValueError("invalid parameter range")
    length = budget/H
    d = (T-length)/2
    basis = list(monomials(min(n, ORDER)))
    M = as_ball_matrix(n, r, g, eps, bg, basis)
    N = as_ball_matrix(n, r, g, eps, bg+H, basis)
    Q0 = (M*ball(d)).exp()
    P = (N*ball(length)).exp()
    row = len(basis)
    # E = sum U^m E_m. Initial pure powers U^m index the columns.
    result = {}
    for j in range(4):
        W = Q0*P*Q0
        for m in range(2, 5):
            result[m, j] = W[row, basis.index((0,)*m)]
        # d/ds exp(M(2d-s)) P exp(Ms) inserts P M - M P
        P = P*M - M*P
    a = ball(eps*(g-r)+bg)
    margin = a - ball(H)*((a*ball(d)).exp()-1)
    curvature = result[2, 2]
    if not curvature > 0:
        raise ArithmeticError("curvature sign unresolved")
    c1 = -result[3, 1]/curvature
    c2 = -(result[4, 1]+result[3, 2]*c1+result[2, 3]*c1**2/2)/curvature
    return result, c1, c2, margin


def near_zero(x):
    if not (x.contains(0) and abs(x) < arb("1e-43")):
        raise ArithmeticError("expected a tight enclosure containing zero", x)


def within(x, lo, hi):
    if not (x > ball(lo) and x < ball(hi)):
        raise ArithmeticError("enclosure failed", x, lo, hi)


def check_symmetric(n, j, T=20, budget=1, H='1/10', eps='1/2', background=0):
    delta = Q(j, 50)
    r, g = 1-delta/2, 1+delta/2
    data, c1, c2, margin = coefficients(n, r, g, T, budget, H, eps, background)
    if not margin > 0:
        raise ArithmeticError("strict cap condition failed")
    H, eps, bg = map(Q, (H, eps, background))
    length = Q(budget)/H
    d = (Q(T)-length)/2
    a = ball(eps*delta+bg)
    D = (-a*ball(d)).exp()
    E = (-(a+ball(H))*ball(length)).exp()
    A, F = (1-D)/a, (1-E)/(a+ball(H))
    C = F+E*A
    expected = ball(eps)*A*C*ball((2*n-1)*delta-(n-1))/2
    near_zero(c1 - expected)
    near_zero(data[2, 1])
    near_zero(data[2, 3])
    near_zero(data[2, 2] - ball(4*comb(n,2)*eps**2*r*H)*F*D)
    return data, c1, c2


if __name__ == '__main__':
    for n in (2, 3, 5, 9):
        for j in (1, 5, 15, 20, 25):
            check_symmetric(n, j)
    print("20 symmetric cases passed.")
    for n in (2, 3, 5, 9):
        for j in (3, 10, 20, 32):
            check_symmetric(n, j, T=7, budget='6/5', H='1/4', eps='3/4', background='2/15')
    print("16 additional cases passed with positive background and different pulse parameters.")
    for n in (2, 3, 5):
        E, c1, c2 = check_symmetric(n, 20)
        print("rho=4/5 gamma=6/5 n=", n, "c1", c1, "c2", c2)
        if n==3:
            # c1 vanishes by the analytic identity, not by a floating-point test.
            near_zero(E[3, 1])
            within(E[2, 2], '0.27965104', '0.27965105')
            within(E[4, 1], '4.94480682', '4.94480683')
            within(c2,'-17.682062','-17.682061')
            within(E[4, 1]**2/(2*E[2, 2]),'43.717188','43.717189')
            print("E_2''(d)", E[2, 2])
            print("E_4'(d)", E[4, 1])
            print("critical cost coefficient", E[4, 1]**2/(2*E[2, 2]))
    for r, g, low, high in [('4/5','13/10','1.15975','1.15976'),
                           ('19/20','21/20','-21.14156','-21.14155')]:
        E, c1, c2, margin = coefficients(5, r, g)
        if not margin > 0:
            raise ArithmeticError("cap check failed")
        within(c1, low, high)
        print("n=5",r,g,"c1",c1,"fourth-order cost coefficient", E[2, 2]*c1**2/2)

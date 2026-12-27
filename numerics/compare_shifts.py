"""Compare fixed starts rigorously, then find nearby stationary starts numerically.

The reported counts use 10,000 cells. The local root check does not prove
optimality among pulses or among arbitrary controls at U = 0.01.
"""
from math import comb
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from flint import arb, ctx
from certify_selection import Phase, q


def count(start, r, g):
    off, on = [Phase(h, r, g, q(1, 100)) for h in (q(0), q(1, 10))]
    state = [arb(0) for _ in range(6)]
    for phase, duration, steps in ((off,start,110), (on,10,200), (off,10-start,110)):
        dt = arb(duration)/steps
        if not dt < q(51,1000):
            raise ArithmeticError('Time step too large')
        for _ in range(steps):
            state = phase.step(state, dt, 22)
    return 10000*state[-1]


def value(s, rho, gamma, U=0.01):
    indices = np.arange(6)
    R, G = rho**indices, gamma**indices
    M = np.array([[comb(5-j,k-j)*U**(k-j)*(1-U)**(5-k) if k>=j else 0.
                   for j in indices] for k in indices])*R
    y = np.zeros(7,complex)
    y[0] = 1
    for rate,duration in ((0.,s),(.1,10.),(0.,10-s)):
        def deriv(t,state):
            f = state[:6]
            feedback = 0.5*(f@G)/(f@R)
            dy = feedback*(M@f) - (0.5*G+indices*rate)*f + rate*np.roll(indices*f,-1)
            return duration*np.r_[dy,feedback*(M[2,:2]@f[:2])]
        sol = solve_ivp(deriv,(0,1),y,rtol=1e-13,atol=1e-16,method='DOP853')
        if not sol.success:
            raise ArithmeticError(sol.message)
        y = sol.y[:,-1]
    return y[6]*10000


if __name__ == '__main__':
    ctx.prec = 192
    savings = []
    for r,g,millis in ((80,130,5008),(95,105,4746)):
        rho,gamma = q(r,100),q(g,100)
        saved = count(q(5),rho,gamma)-count(q(millis,1000),rho,gamma)
        savings.append(saved)
        # Complex step differentiates the three phase flows in their durations.
        def grad(t):
            return value(t+1e-15j,r/100,g/100).imag*1e15
        root = brentq(grad,4,6,xtol=1e-12)
        if not (grad(root-.001)<0<grad(root+.001) and round(1000*root)==millis):
            raise ArithmeticError('Root check failed')
        print('Numerical stationary start %.8f, comparison start %.3f' % (root,millis/1000))
        print('Certified saving at comparison start per 10000:',saved)
    a,b=savings
    if not (q(18649,10**9)<a<q(18650,10**9) and q(82122,10**6)<b<q(82123,10**6) and 4400<b/a<4410):
        raise ArithmeticError('Saving check failed')
    print('Ratio of savings at the two comparison starts:',b/a)

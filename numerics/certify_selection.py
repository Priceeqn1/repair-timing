"""Enclose matched-pulse effects in the full five-locus model.

Run python -m pip install python-flint==0.9.0 and then
python certify_selection.py. No network or data files needed for the check.
Adapted from the author's repair-timing/validated_pulse/certify.py.
All model parameters are exact rationals converted to Arb balls.
The Taylor method uses a verified first-exit bound on every step.
"""

from math import comb
from flint import arb, ctx, fmpq

N = 5
def q(p, d=1):
    return arb(fmpq(p,d))

def dot(row, v):
    return sum((a*b for a,b in zip(row,v)),arb(0))

class Phase:
    def __init__(self, repair, rho, gamma, U):
        r = [rho**i for i in range(N+1)]
        g = [gamma**i for i in range(N+1)]
        def birth(k,j):
            if j>k:
                return arb(0)
            return r[j]*comb(N-j,k-j)*U**(k-j)*(1-U)**(N-k)
        births=[[birth(k,j) for j in range(N+1)] for k in range(1,N+1)]
        births.append([birth(2,0), birth(2,1)]+[arb(0)]*(N-1))
        self.source=[row[0] for row in births]
        self.birth=[[v-row[0] for v in row[1:]] for row in births]
        self.denom=[v-1 for v in r[1:]]
        self.extra=[q(1,2)*(gj-rj) for gj,rj in zip(g[1:],r[1:])]
        self.loss=[q(1,2)*g[k]+k*repair for k in range(1,N+1)]
        self.inflow=[(k+1)*repair for k in range(1,N)]
        self.eps=q(1,2)

    def jet(self, state, order):
        # Normalized Taylor coefficients of f1,...,f5 and cumulative entry per cell.
        coeff=[state]
        den,delta,flux=[],[],[]
        for j in range(order):
            f=coeff[j][:N]
            den.append(dot(self.denom,f)+int(j==0))
            if not den[0]>0:
                raise ValueError("feedback denominator not enclosed away from zero")
            numerator=dot(self.extra,f)-sum((den[i]*delta[j-i] for i in range(1,j+1)),arb(0))
            delta.append(numerator/den[0])
            flux.append([dot(row,f)+(base if j==0 else 0)
                         for row,base in zip(self.birth,self.source)])
            # Additional rows can track individual routes without changing the class equations.
            deriv=[self.eps*flux[j][k]+sum((delta[i]*flux[j-i][k] for i in range(j+1)),arb(0))
                   for k in range(len(self.birth))]
            for k in range(N):
                deriv[k]-=self.loss[k]*f[k]
            for k in range(N-1):
                deriv[k]+=self.inflow[k]*f[k+1]
            coeff.append([v/(j+1) for v in deriv])
        return coeff

    def step(self, state, dt, order):
        # A first-exit test validates the tube between the two endpoints.
        pad=q(1,50)
        tube=[v+arb(0,pad) for v in state]
        rhs=self.jet(tube,1)[1]
        if not all(dt*abs(v)<pad for v in rhs):
            raise ValueError("inconclusive first-exit test; use smaller steps")
        remainder=self.jet(tube,order)[order]
        terms=self.jet(state,order-1)
        result=remainder
        for term in reversed(terms):
            result=[a+dt*b for a,b in zip(term,result)]
        return result


def entries(rho, gamma, U, duration, late, order=22, steps_per_time=20):
    # B=1, nu_b=0. T=20. Exact starts are half-integers or integers.
    off=Phase(q(0),rho,gamma,U)
    on=Phase(q(1,duration),rho,gamma,U)
    slack=(20-duration)*steps_per_time
    left=slack if late else slack//2
    if slack%2:
        raise ValueError("Pulse boundaries must fall on the time grid.")
    state=[arb(0) for _ in range(N+1)]
    dt=q(1,steps_per_time)
    for phase,count in [(off,left),(on,duration*steps_per_time),(off,slack-left)]:
        for _ in range(count):
            state=phase.step(state,dt,order)
    return state[-1]

def percent(rho,gamma,U,duration):
    c=entries(rho,gamma,U,duration,False)
    l=entries(rho,gamma,U,duration,True)
    if not (l>0 and c>0):
        raise ArithmeticError("Unresolved denominator or numerator")
    return 100*(l/c-1)

def main():
    ctx.prec=192
    # Each pair specifies the floor of 100 times the percentage
    # for stronger and weaker selection. All comparisons use ball bounds.
    targets={(1,10):(282,683), (1,5):(573,1443),
             (5,10):(253,224), (5,5):(522,283)}
    for (u,duration),bounds in targets.items():
        values=[]
        for (r,g),lower in zip([(80,130),(95,105)],bounds):
            result=percent(q(r,100),q(g,100),q(u,100),duration)
            if not (q(lower,100)<result<q(lower+1,100)):
                raise ArithmeticError("Target interval was not certified")
            print(f'U={u}/100, duration={duration}, rho={r}/100, gamma={g}/100',
                  f'percentage in ({lower}/100, {lower+1}/100)',flush=True)
            values.append(result)
        strong,weak=values
        if not ((u==1 and weak>strong>0) or (u==5 and strong>weak>0)):
            raise ArithmeticError("No strict ordering was established")
    print('All eight enclosures and four orderings verified.')

if __name__=='__main__':
    main()

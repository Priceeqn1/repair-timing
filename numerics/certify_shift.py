"""Validated forward Taylor integration for two repair schedules (python-flint)."""
from argparse import ArgumentParser
from math import comb
from flint import arb, ctx, fmpq

N = 5
def q(p, d=1):
    return arb(fmpq(p,d))

def dot(row, v):
    return sum((a*b for a,b in zip(row,v)),arb(0))

class Phase:
    def __init__(self, repair):
        r = [q(4,5)**i for i in range(N+1)]
        g = [q(13,10)**i for i in range(N+1)]
        U = q(1,100)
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
            deriv=[self.eps*flux[j][k]+sum((delta[i]*flux[j-i][k] for i in range(j+1)),arb(0))
                   for k in range(N+1)]
            for k in range(N):
                deriv[k]-=self.loss[k]*f[k]
            for k in range(N-1):
                deriv[k]+=self.inflow[k]*f[k+1]
            coeff.append([v/(j+1) for v in deriv])
        return coeff

    def step(self, state, dt, order):
        # A first-exit test validates the tube between the two endpoints.
        pad=q(1,100)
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

def outcome(start,order,substeps):
    off,on=Phase(q(0)),Phase(q(1,10))
    state=[arb(0) for _ in range(N+1)]
    for model,duration,count in [(off,start,substeps),(on,10,2*substeps),(off,10-start,substeps)]:
        dt=arb(duration)/count
        for _ in range(count):
            state=model.step(state,dt,order)
    return 100*state[-1]

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--order',type=int,default=24)
    parser.add_argument('--substeps',type=int,default=80)
    parser.add_argument('--bits',type=int,default=192)
    args=parser.parse_args()
    assert args.order>=2 and args.substeps>=1 and args.bits>=32
    ctx.prec=args.bits
    center=outcome(fmpq(5),args.order,args.substeps)
    later=outcome(fmpq(626,125),args.order,args.substeps)
    difference=center-later
    print('Centered, entries per 100:',center)
    print('Shifted, entries per 100:',later)
    print('Centered minus shifted:',difference)
    assert difference>0, "precision insufficient to resolve the sign"
    assert q(186492453,10**15)<difference<q(186492454,10**15), "target enclosure failed"
if __name__=='__main__':
    main()

"""Enclose the crossing and the derivative of c3-c2 over [1.21,1.30]."""
from fractions import Fraction as Q
from flint import arb, arb_series, ctx, fmpq

LEFT, RIGHT = Q(121,100), Q(13,10)
ROOT_LO = Q("1.292102191403424")
ROOT_HI = Q("1.292102191403426")

def ball(x):
    q=Q(x)
    return arb(fmpq(q.numerator,q.denominator))

def survival(k,t):
    return (1-(-k*t).exp())/k

def two_hit_coefficients(k,m,x_start,z_start,e,r):
    # z(t) = constant + slow exp(-k t) + fast exp(-m t).
    equilibrium_x=e/k
    constant=e*(1+2*r*equilibrium_x)/m
    slow=2*e*r*(x_start-equilibrium_x)/(m-k)
    return constant,slow,z_start-constant-slow

def components(g):
    e,r,H=ball("0.5"),ball("0.8"),ball("0.1")
    d,L=5,10
    a=e*(g-r)
    b=e*(g*g-r*r)
    k,m=a+H,b+2*H
    decay=(-a*d).exp()
    u=survival(a,d)
    D=survival(k,L)
    E=(-k*L).exp()
    curvature=4*e*e*r*H*D*decay
    feedback=a*u*(D+E*u)/2

    x0=e*u
    C,V,W=two_hit_coefficients(a,b,0,0,e,r)
    z0=C+V*decay+W*(-b*d).exp()
    dx0=e*decay
    dz0=e*(1+2*r*x0)-b*z0
    C,V,W=two_hit_coefficients(k,m,x0,z0,e,r)
    dV=2*e*r*dx0/(m-k)
    dW=dz0-dV

    # Z=1/k + E*(u-1/k)*exp(k*t), ∂s Z=-decay*E*exp(k*t).
    # Integrate (∂s Z)*z + Z*(∂s z) over the on-phase.
    Gm=survival(m,L)
    Gdiff=survival(m-k,L)
    weighted_z=C*survival(-k,L)+V*L+W*Gdiff
    integrated_dz=dV*D+dW*Gm
    weighted_dz=dV*L+dW*Gdiff
    derivative=-decay*E*weighted_z+integrated_dz/k+E*(u-1/k)*weighted_dz
    repair=-2*e*r*H*derivative/curvature
    return feedback,repair

def interval(lo,hi):
    return arb(ball((lo+hi)/2),ball((hi-lo)/2))

def slope(g):
    B,R=components(g)
    return B+R

def check():
    ctx.dps=65
    left_value,right_value = (slope(ball(x)) for x in (ROOT_LO, ROOT_HI))
    assert left_value < 0 < right_value
    print("root bracket residuals:",left_value,right_value)
    # Every accepted series bounds S'(g) at EVERY real g in its closed cell.
    # Pass a quantitative lower bound to give the result a margin.
    pending=[(LEFT,RIGHT)]
    accepted=[]
    while pending:
        lo,hi=pending.pop()
        jet=arb_series([interval(lo,hi),1],prec=2)
        feedback,repair=components(jet)
        value=feedback[1]+repair[1]
        if (value.is_finite() and value>3 and value<10 and
                feedback[0]>0 and feedback[1]<0 and repair[0]<0 and repair[1]>0):
            accepted.append(value)
        else:
            assert hi-lo>Q(1,10**8), "interval derivative could not be verified"
            mid=(lo+hi)/2
            pending.extend(((lo,mid),(mid,hi)))
    print("cover cells:",len(accepted),"proved 3 < S'(g) < 10 across [1.21,1.30]")
    print("also proved B>0, R<0, B' < 0 and R' > 0 on every cell")
    print("B and R at the bracket:",*components(interval(ROOT_LO,ROOT_HI)))
    print("derivative at the bracket:",slope(arb_series([interval(ROOT_LO,ROOT_HI),1],prec=2))[1])
    print("endpoint slopes:",slope(ball(LEFT)),slope(ball(RIGHT)))
if __name__=="__main__":
    check()

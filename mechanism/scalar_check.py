"""Independent scalar quadrature of the feedback and repair-return terms."""
from math import exp, expm1
from scipy.integrate import quad

def survival_integral(rate,time):
    return -expm1(-rate*time)/rate

def evaluate(g):
    e,r,H,L,d = .5,.8,.1,10.,5.
    a,b = e*(g-r), e*(g*g-r*r)
    k,m = a+H,b+2*H
    G = survival_integral
    u0=G(a,d)
    YZ=u0*(G(k,L)+exp(-k*L)*u0)
    curvature=4*e*e*r*H*G(k,L)*exp(-a*d)
    feedback=a*YZ/2
    # Leading two-hit class and its start-time derivative at the first edge.
    x0=e*u0
    z0=quad(lambda t: exp(-b*(d-t))*e*(1+2*r*e*G(a,t)),0,d)[0]
    dx0=e*exp(-a*d)
    dz0=e*(1+2*r*x0)-b*z0
    def integrand(u):
        x=lambda t:x0*exp(-k*t)+e*G(k,t)
        z=exp(-m*u)*z0+quad(lambda t:exp(-m*(u-t))*e*(1+2*r*x(t)),0,u)[0]
        dz=exp(-m*u)*dz0+quad(lambda t:exp(-m*(u-t))*2*e*r*dx0*exp(-k*t),0,u)[0]
        Z=G(k,L-u)+exp(-k*(L-u))*u0
        dZ=-exp(-k*(L-u)-a*d)
        return dZ*z+Z*dz
    repair=-2*e*r*H*quad(integrand,0,L)[0]/curvature
    return feedback,repair

if __name__=='__main__':
    from mechanism import component
    from fractions import Fraction
    for g in (Fraction(121,100),Fraction(13,10)):
        numbers=evaluate(float(g))
        for value,key in zip(numbers,('feedback','repair return')):
            lo,hi=component(g,key)
            assert abs(value-float((lo+hi)/2)) < 1e-12
        print(float(g),*numbers,sum(numbers))

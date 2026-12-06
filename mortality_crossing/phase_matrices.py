"""Arb phase propagators with Baller precision checks; see README."""
from flint import arb, arb_mat, ctx
import baller

def displacement(n, mortality, dps):
    with ctx.workdps(dps):
        e,r,g = arb(1)/2,arb(4)/5,arb(mortality)/100
        a,b = e*(g-r),e*(g*g-r*r)
        def phase(h):
            m = arb_mat(7,7)
            m[1,0],m[1,1] = e,-(a+h)
            m[2,1],m[2,2] = 2*e,-2*(a+h)
            m[3,0],m[3,1],m[3,3] = e,2*e*r,-(b+2*h)
            m[4,0],m[4,1],m[4,2] = -e*(n-1),n*(a-e)-(n-1)*e*r,n*a*r
            m[4,3],m[4,4] = (n-1)*h,-(a+h)
            m[5,0],m[5,1] = e,2*e*r
            m[6,0],m[6,1] = -e*(n-2),n*(a-e)-2*e*(n-2)*r
            m[6,2],m[6,4] = 2*n*a*r,2*e*r
            return m
        h=arb(1)/10
        off=phase(0)
        E=(5*off).exp()
        P=(10*phase(h)).exp()
        derivative=E*(P*off-off*P)*E
        curvature=4*e*e*r*h*(1-(-10*(a+h)).exp())/(a+h)*(-5*a).exp()
        assert derivative[5,0].contains(0)
        return -derivative[6,0]/curvature

if __name__=="__main__":
    baller.verify()
    for g in (130,121):
        for n in (2,3,4,5):
            result=baller.solve(lambda d:displacement(n,g,d),target_digits=22)
            print(g,n,result)

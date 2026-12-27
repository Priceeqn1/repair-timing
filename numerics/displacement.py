"""Independently check the affine start derivative and the adjoint endpoint formula.

All inputs are rational. Compare the closed form, the return adjoint and
Taylor coefficients obtained from the unscaled population equations.
"""
from fractions import Fraction as Q
from math import comb
from flint import arb_mat
from raw_series import coefficients, ball, near_zero, within


def kernels(x,y,t):
    # G_x, G_y, M_{x,y}, P_{x,y}. Here y>x since gamma+rho>1.
    X,Y = (1-(-x*t).exp())/x, (1-(-y*t).exp())/y
    P = (X-Y)/(y-x)
    return X,Y,Y-x*P,P


def adjoint(eps,rho,l1,l2,bg,H,d,ell):
    # 1,Y,x_2,u_1 followed by a separate backward system for 1,Z,q_2,q_1.
    def flow(nu,time,reverse):
        a,b = l1+nu,l2+2*nu
        M = [[0,0,0,0],[1,-a,0,0]]
        if reverse:
            M += [[0,nu,-b,0],[0,0,2*eps**2*rho,-a]]
        else:
            M += [[eps,2*eps**2*rho,-b,0],[0,0,nu,-a]]
        return (arb_mat(M)*time).exp()
    def endpoints(reverse):
        left=flow(bg,d,reverse)*arb_mat([[1],[0],[0],[0]])
        right=flow(bg+H,ell,reverse)*left
        return (right,left) if reverse else (left,right)
    def phi(f,p):
        Y,X,u = [f[i,0] for i in (1,2,3)]
        Z,q2,q1 = [p[i,0] for i in (1,2,3)]
        return (Z-2*q2)*X-u*Z-q1*Y
    f,g=endpoints(False)
    p,q=endpoints(True)
    return H*(phi(g,q)-phi(f,p))


def check(n,rho,gamma,parameters):
    T,budget,H,eps,bg=parameters
    raw,linear,_,margin=coefficients(n,rho,gamma,*parameters)
    if not margin>0:
        raise ArithmeticError('Case does not have a strictly binding cap')
    ell=ball(budget/H)
    d=ball((T-budget/H)/2)
    r,g,H,eps,bg=map(ball,[rho,gamma,H,eps,bg])
    delta,sigma=g-r,g+r
    l1,l2=eps*delta,eps*delta*sigma
    a,b=l1+bg,l2+2*bg
    X,V,M0,P0=kernels(a,b,d)
    F,_,M1,P1=kernels(a+H,b+2*H,ell)
    C=F+X*(-(a+H)*ell).exp()
    curv=2*H*F*(-a*d).exp()
    factor=(X*V-P0)*M1+M0*P1
    if not (factor>0 and curv>0 and M0>0 and M1>0 and P0>0 and P1>0):
        raise ArithmeticError('Kernel sign unresolved')
    A=l1*X*C/2
    B=eps*sigma*(1-delta)*H*factor/curv
    slope=n*A-(n-1)*B
    Iprime=adjoint(eps,r,l1,l2,bg,H,d,ell)
    scale=2*comb(n,2)*eps**2*r
    near_zero(Iprime-eps*curv*B)
    near_zero(raw[2,2]-scale*curv)
    near_zero(raw[3,1]+scale*curv*slope)
    near_zero(linear-slope)
    if gamma-rho==1:
        near_zero(B)
    elif not (B*ball(1-gamma+rho)>0):
        raise ArithmeticError('Wrong sign for return coefficient')
    return A,B,slope


if __name__=='__main__':
    standard=(Q(20),Q(1),Q(1,10),Q(1,2),Q(0))
    other=(Q(7),Q(6,5),Q(1,4),Q(3,4),Q(2,15))
    cases=[(80,130),(95,105),(80,120),(50,150),(40,160),(70,118),(65,140),(90,102)]
    for n in (2,3,5,9):
        for r,g in cases:
            check(n,Q(r,100),Q(g,100),other)
    print('32 positive-background checks of the adjoint, closed form and unscaled series passed.')
    for r,g,bounds in [(80,130,('1.01924','1.01925','0.98411','0.98412','1.15975','1.15976')),
                       (95,105,('0.68198','0.68199','6.13787','6.13788','-21.14156','-21.14155'))]:
        values=check(5,Q(r,100),Q(g,100),standard)
        print('Five loci, rho and gamma in hundredths',r,g)
        for name,value,lo,hi in zip(('alpha','beta','slope'),values,bounds[::2],bounds[1::2]):
            within(value,lo,hi)
            print(name,value)

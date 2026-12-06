"""Enclose the first displacement of the entry-minimizing sliding pulse.

Python 3 standard library. All interval endpoints and arithmetic use integers
in units of 10**-45. No ODE solver or floating-point computation enters the check.
The state order is 1, x, x^2, z, v, J0, J1. See README.md for the perturbation equations.
"""
from fractions import Fraction as Q
from math import factorial

SCALE = 10**45
DIM = 7
TERMS = 38

def up(a, b):
    return -((-a) // b)

def point(q):
    q = Q(q) * SCALE
    return (q.numerator // q.denominator, up(q.numerator, q.denominator))

def plus(a, b):
    return a[0]+b[0], a[1]+b[1]

def minus(a, b):
    return a[0]-b[1], a[1]-b[0]

def times(a, b):
    products = [x*y for x in a for y in b]
    return min(products)//SCALE, up(max(products), SCALE)

def div_int(a, k):
    return a[0]//k, up(a[1], k)

def map2(op, a, b):
    return [[op(x,y) for x,y in zip(row,other)] for row,other in zip(a,b)]

def matmul(a,b):
    out = []
    for row in a:
        line = []
        for col in zip(*b):
            bounds = [times(x,y) for x,y in zip(row,col)]
            line.append((sum(t[0] for t in bounds),sum(t[1] for t in bounds)))
        out.append(line)
    return out

def generator(h,n=5,r=Q(4,5),g=Q(13,10)):
    e=Q(1,2)
    a, b, d = e*(g-r), e*(g*g-r*r), n*e*(g-r)
    rows = [
        [0,0,0,0,0,0,0],
        [e,-(a+h),0,0,0,0,0],
        [0,2*e,-2*(a+h),0,0,0,0],
        [e,2*e*r,0,-(b+2*h),0,0,0],
        [-e*(n-1),d-e*(n-1)*r-e*n,d*r,(n-1)*h,-(a+h),0,0],
        [e,2*e*r,0,0,0,0,0],
        [-e*(n-2),d-2*e*(n-2)*r-e*n,2*r*d,0,2*e*r,0,0],
    ]
    return [[point(v) for v in row] for row in rows]

def propagator(A, duration):
    """Taylor series at small norm, a proved tail, then interval squaring."""
    B = [[times(point(duration),x) for x in row] for row in A]
    squarings = 0
    while max(sum(max(abs(lo),abs(hi)) for lo,hi in row) for row in B)>SCALE:
        B = [[div_int(x,2) for x in row] for row in B]
        squarings += 1
    identity = [[point(int(i==j)) for j in range(DIM)] for i in range(DIM)]
    total = term = identity
    for k in range(1,TERMS+1):
        term = [[div_int(x,k) for x in row] for row in matmul(term,B)]
        total = map2(plus,total,term)
    # For ||B||_infty <= 1, the omitted norm is at most 2/(TERMS+1)!.
    err = up(2*SCALE,factorial(TERMS+1))
    total = [[(lo-err,hi+err) for lo,hi in row] for row in total]
    for _ in range(squarings):
        total = matmul(total,total)
    return total

def print_bounds(label, x):
    from decimal import Decimal, localcontext
    with localcontext() as c:
        c.prec=70
        print(label, *(Decimal(v)/Decimal(SCALE) for v in x))

def run(n, r=Q(4,5),g=Q(13,10)):
    A = generator(0,n,r,g)
    E = propagator(A,5)
    P = propagator(generator(Q(1,10),n,r,g),10)
    # W(s) = exp(A(10-s)) P exp(As). At s=5 its first/second
    # derivatives sandwich the first/second commutator between E on each side.
    bracket = map2(minus,matmul(P,A),matmul(A,P))
    second = map2(minus,matmul(bracket,A),matmul(A,bracket))
    derivative = matmul(E,matmul(bracket,E))
    curvature = matmul(E,matmul(second,E))[5][0]
    slope = derivative[6][0]
    assert derivative[5][0][0] <= 0 <= derivative[5][0][1]
    assert curvature[0]>0
    return tuple(-x for x in slope[::-1]),curvature

def coefficient(n,r=Q(4,5),g=Q(13,10)):
    num,den=run(n,r,g)
    bounds=[Q(a,b) for a in num for b in den]
    return min(bounds),max(bounds)

def report(n, g):
    lo,hi = coefficient(n,g=g)
    scale = 10**9
    lower,upper=(lo*scale).__floor__(),(hi*scale).__ceil__()
    print(f"n={n}: [{lower}/{scale}, {upper}/{scale}]")
    return lo,hi

if __name__=="__main__":
    for g in (Q(13,10),Q(121,100)):
        print(f"mortality factor {g}")
        vals = {n: report(n,g) for n in (2,3,4,5)}
        if g==Q(13,10):
            assert vals[2][0]>0 and vals[3][0]>vals[2][1]
        else:
            assert vals[3][0]>0 and vals[4][1]<0
        slope_bounds=(vals[3][0]-vals[2][1],vals[3][1]-vals[2][0])
        print("slope approximately", float(slope_bounds[0]))

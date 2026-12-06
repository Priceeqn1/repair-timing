"""Certified additive decomposition of c_(n+1)-c_n for a sliding pulse."""
from fractions import Fraction as Q
from locus_certificate import generator, point, matmul, map2, minus, propagator, coefficient

def channel_generator(g, h, channel):
    e, r = Q(1,2), Q(4,5)
    a = e*(g-r)
    # Columns are 1, x, x², z. F drives w; G adds directly to the entry rate.
    terms = {
        "feedback": ((0,a,a*r,0), (0,a,2*r*a,0)),
        "pristine": ((0,-e,0,0), (0,-e,0,0)),
        "single-class birth probabilities": ((-e,-e*r,0,0), (-e,-2*e*r,0,0)),
        "repair return": ((0,0,0,h), (0,0,0,0)),
    }
    if channel == "feedback via parents":
        F,G = terms["feedback"][0], (0,0,0,0)
    elif channel == "feedback at entry":
        F,G = (0,0,0,0), terms["feedback"][1]
    else:
        F,G = terms[channel]
    M = generator(h,n=2,g=g)
    M[4][:4] = [point(v) for v in F]
    M[6][:4] = [point(v) for v in G]
    return M

def quotient(x,positive):
    assert positive[0]>0
    ends = [Q(-u,v) for u in x for v in positive]
    return min(ends),max(ends)

def component(g, channel):
    A = channel_generator(g,0,channel)
    E = propagator(A,5)
    P = propagator(channel_generator(g,Q(1,10),channel),10)
    bracket = map2(minus,matmul(P,A),matmul(A,P))
    edge = matmul(E,matmul(bracket,E))
    second = map2(minus,matmul(bracket,A),matmul(A,bracket))
    curvature = matmul(E,matmul(second,E))[5][0]
    return quotient(edge[6][0],curvature)

channels = ("feedback","pristine","single-class birth probabilities","repair return")

def bounds(x):
    s=10**9
    return f"[{(s*x[0]).__floor__()}/{s}, {(s*x[1]).__ceil__()}/{s}]"

def audit():
    for g in (Q(121,100),Q(13,10)):
        print("mortality",g)
        parts = [component(g,k) for k in channels]
        for k,v in zip(channels,parts):
            print(k, bounds(v))
        for x in parts[1:3]:
            assert x[0]<=0<=x[1]
        assert all(x[1]-x[0]<Q(1,10**28) for x in parts)
        total = tuple(map(sum,zip(*parts)))
        c2,c3 = coefficient(2,g=g),coefficient(3,g=g)
        original = (c3[0]-c2[1],c3[1]-c2[0])
        assert max(original[0],total[0])<=min(original[1],total[1])
        print("total",bounds(total))
        legs=[component(g,k) for k in ("feedback via parents","feedback at entry")]
        for name,val in zip(("feedback via parents","feedback at entry"),legs):
            print(name,bounds(val))
        lo,hi = map(sum,zip(*legs))
        assert max(lo,parts[0][0])<=min(hi,parts[0][1])
        # The same decomposition predicts the displacement for any n.
        for n in (2,3,4,5):
            lo = n*parts[0][0]+(n-1)*parts[3][0]
            hi = n*parts[0][1]+(n-1)*parts[3][1]
            ref = coefficient(n,g=g)
            assert max(lo,ref[0])<=min(hi,ref[1])
if __name__=="__main__":
    audit()

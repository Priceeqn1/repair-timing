# A unique mortality crossing for the first-order locus-count slope

## Result

For the pristine finite-locus model let s be the start of the repair pulse and let the objective count class-2 births from parents carrying fewer than two lesions. Set ε=1/2, r=ζρ=4/5, T=20, pulse height H=1/10, width L=10, and background repair zero. Let U be constant per intact locus. Within translations of this pulse, the minimizing start has expansion s*(U)=5+c_n(g)U+O_n(U²) at each fixed locus count n≥2 and g=ζγ. The coefficient compares starts in the units of model time per unit per-locus input.

On [1.21,1.30], S(g)=c3(g)−c2(g) has exactly one zero. It lies strictly between 1.292102191403424 and 1.292102191403426. Below this zero S<0 and above it S>0. The derivative at the root is approximately 4.53430815556. The margin 3<S'<10 is certified on the entire interval.

## Mathematical reduction used by the scalar verifier

Write a=ε(g−r), b=ε(g²−r²), k=a+H, m=b+2H, and d=(T−L)/2. The preceding first-variation calculation gives c_n=nB+(n−1)R, so S=B+R. Here B is the contribution from feedback at entry, and R is that of repair returning cells from class 2 to class 1. Put G_j(t)=(1−exp(−jt))/j, u=G_a(d), D=G_k(L), and E=exp(−kL). The scalar formulas are

    B = a u (D + E u)/2
    R = −2εrH [∂s ∫_0^L Z_s(t) z_s(t) dt] at s=d / J0''(d)
    J0''(d) = 4ε²r H D exp(−ad).

Here t is measured from the start of the pulse, z is the leading normalized two-lesion frequency, and Z is the backward one-hit opportunity function. In these formulas the leading normalized one- and two-lesion frequencies x,z solve

    dx/dt = ε−(a+h)x,     dz/dt = ε(1+2rx)−(b+2h)z.

For a constant phase, abbreviate the rates by k0=a+h, m0=b+2h. If (x_i,z_i) are the initial values, its two-lesion solution is C+V exp(−k0 t)+W exp(−m0 t), with

    C=ε(1+2rε/k0)/m0,  V=2εr(x_i−ε/k0)/(m0−k0),  W=z_i−C−V.

Use this formula first with h=0 and pristine data to find the initial pulse values x0,z0. Their start derivatives at s=d are ε exp(−ad) and ε(1+2rx0)−b z0. Hence the on-phase start derivatives of C,V,W are 0, 2εr x0'/(m−k), and z0'−V'. The backward function on the pulse is 1/k+E(G_a(T−s−L)−1/k)exp(kt). Its start derivative at d is −E exp(−ad)exp(kt). The code integrates the resulting exponential terms exactly in form, evaluating each expression in ball arithmetic. All rate denominators stay away from zero on the stated parameter interval.

## Verification

Install python-flint 0.9.0 and run from this directory:

    python certify_crossing.py

The rational bracket endpoints have strictly negative and strictly positive residuals, respectively. For uniqueness the script splits the **entire** rational interval. For each closed subinterval I it evaluates the formula at the truncated series g+t (mod t²) with constant coefficient an Arb ball enclosing I and linear coefficient one. Its linear coefficient encloses S'(g) for every g in I by the chain rule. A cell is accepted only after its derivative lies strictly between 3 and 10 and the two components satisfy B>0, B'<0, R<0, R'>0. The 128 accepted cells cover the initial interval by construction. Thus S is strictly increasing there, and both the existence and uniqueness conclusions follow. The scalar enclosure at the root gives B≈1.0225089277 and R≈−1.0225089277.

A second check evaluates c3 and c2 separately using seven-dimensional phase matrix exponentials. It verifies that their difference overlaps the scalar enclosure at both root-bracket endpoints and has the certified sign. Tested with BootLoops commit 95dfb7251f00d05a1c5a5184bde1a2ce5ebad270. If the toolkit is cloned next to this directory, run:

    PYTHONPATH=../bootloops/tools/baller python check_bracket.py

Both checks share the finite-locus perturbation equations. The root-bracket cross-check uses a different evaluation; the full derivative cover is supplied by the scalar verifier.

## Interpretation and scope

At the crossing, c_n=B for every finite n≥2: the individual pulse still moves later to first order, while the effect of adding a locus vanishes. The result classifies the slope across locus count at fixed per-locus input and only to first order at U=0. If the comparison holds genome-wide input μ=nU fixed, the corresponding coefficient per unit μ is c_n/n, and its adjacent difference is R/[n(n+1)] (strictly negative throughout this interval). This distinct comparison does not acquire the reported sign change. The certificate makes no uniqueness claim beyond [1.21,1.30] or for unrestricted pulse shapes.

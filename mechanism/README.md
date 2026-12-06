# Why the rare-input timing displacement changes with the locus count

The objective is cumulative entry into exactly class 2 from below, divided by binom(n,2) U². Compare translations of one rectangular repair pulse of height H and width L in [0,T], starting from a pristine population with constant per-locus input U and zero background repair. Write s0=(T−L)/2 and s*(U)=s0+c_n U+O_n(U²). The leading optimum is unique, has positive curvature, and the scaled class flows on each phase are analytic near U=0. Thus c_n=−∂s J1,n(s0)/J0''(s0), with J0 and J1,n the leading and next objective coefficients.

## Source-by-source accounting

Let ε be the pristine rate after feedback, r the per-lesion reproduction factor, g the per-lesion death factor, a=ε(g−r), b=ε(g²−r²), and h the pulse. Write x and z for the leading normalized one- and two-hit frequencies. They obey x'=ε−(a+h)x and z'=ε(1+2rx)−(b+2h)z with zero initial values. For Y=x/ε, let Z be the backward opportunity function solving Z'=(a+h)Z−1 and Z(T)=0. J0=εT+2ε²r∫Y.

Let v_n be the order-U correction in f1/(nU), and let w=v_(n+1)−v_n. For one additional locus, write w'=−(a+h)w+F and (J1,n+1−J1,n)' in time as G+2εrw. By variation of constants its integrated contribution is ∫[G+2εr ZF]. The contributions to the start displacement are the negative start derivatives of these integrals at s0, divided by J0''(s0). The following split follows the sources in the original scaled class equations.

| Source | F (via one-hit parents) | G (at the entry flux) |
|---|---|---|
| Reproductive feedback | ax(1+rx) | ax(1+2rx) |
| Correction to the pristine fraction | −εx | −εx |
| Probability of avoiding damage at other intact loci | −ε(1+rx) | −ε(1+2rx) |
| Repair return from class 2 to class 1 | hz | 0 |

For example, R=ε+nUax+O_n(U²) supplies the feedback row, f0=1−nUx+O_n(U²) supplies the pristine row, and the birth factors (1−U)^(n−1) and (1−U)^(n−2) supply the third row. The scaled class-1 inflow from repair is U(n−1)hz to this order.

## What cancels exactly

Reflecting the pulse about T/2 exchanges Y(t) and Z(T−t). The integrals ∫Y and ∫Z are equal by Fubini applied to the survival kernel exp(−∫(a+h)) on pairs of ordered times. Each is invariant under reflection. So are ∫YZ and ∫1. Finally, putting P=YZ gives P'=Z−Y and P(0)=P(T)=0. Hence ∫Y²Z=∫YZ² by integration of PP'. Consequently ∫Y²Z is also reflection invariant. Every such integral has zero start derivative at the centered pulse. This proves zero contribution for both the pristine and intact-locus rows, and also for the indirect feedback term ∫ZF. These processes can change entry totals while their displacement contributions vanish.

## Two surviving terms

Only the 2ra∫x² part of direct feedback and the 2εr∫Zhz repair return survive. Define their displacement contributions as B and R_ret. The original n-dependent equations weight the former by n and the latter by n−1. The remaining birth and supply terms, including their n-independent pieces, are separately reflection invariant. Therefore

    c_n = n B + (n−1) R_ret,
    c_(n+1)−c_n = B + R_ret.

For the feedback term there is a closed formula. Use G_k(t)=(1−exp(−kt))/k, k=a+H, and d=s0. Then

    B = (a/2) G_a(d) [ G_k(L) + exp(−kL) G_a(d) ] > 0.

Indeed, for I(s)=∫Y² and the reflected start s'=T−L−s, integration by parts with P'=Z−Y gives I(s)−I(s')=(H/2)[P(s+L)²−P(s)²]. At the pulse edges put u=G_a(s), w=G_a(T−L−s), D=G_k(L), and E=exp(−kL). The left edge product is u(D+Ew) and the right edge product is w(D+Eu). Differentiating at the center gives I'(d)=−H P(d)D exp(−ad). Dividing −2raε² I'(d) by J0''(d)=4ε²r H D exp(−ad) gives B. The return contribution is −2εr ∂s(∫Zhz)/J0'' at d. It includes the remaining opportunity for a returned one-hit parent to produce a qualifying birth.

## Results and interpretation

For ε=0.5, r=0.8, T=20, L=10, H=0.1 the certified contributions, rounded to nine decimals, are

| g | Feedback B | Repair return R_ret | Sum |
|---:|---:|---:|---:|
| 1.21 | 1.048862677 | −1.505512210 | −0.456649533 |
| 1.30 | 1.019244797 | −0.984118086 | +0.035126711 |

Feedback favors later repair at both settings. Repair return favors earlier repair at both. As mortality increases between the two examples, the earlier timing contribution weakens by 0.521394124, while the later contribution falls by 0.029617880. Their sum rises by 0.491776244. These are additive contributions to the first derivative with respect to per-locus U. They are not estimates of repair-event counts or experiments that disable a pathway in the full nonlinear system. Changing g alters both a and b and the time weights inside R_ret, so these calculations do not isolate b as the sole cause or establish monotonicity in g.

## Reproduce

Run `python mechanism.py` with standard Python 3. The integer-interval calculation rounds every matrix operation outwards, bounds the matrix-exponential Taylor tail, checks that the component sum overlaps the directly computed c3−c2 enclosure, and checks nB+(n−1)R_ret against separately evaluated c_n for n=2,3,4,5. It reuses the interval backbone in locus_certificate.py. The zero terms above also have analytical proofs.

Run `python scalar_check.py` with SciPy for an independent numerical evaluation using the closed feedback formula and scalar quadrature of ∂s∫Zhz. No finite differencing is required.

# A certified finite-input comparison of two repair pulses

In the full nonlinear five-locus model, a pulse on [5.008,15.008] yields strictly fewer entries into exactly class 2 from below than the centered pulse on [5,15]. This is a comparison at U=0.01, without a rare-input truncation. A single better admissible schedule suffices to exclude the centered pulse as a minimizer for these parameters. The comparison neither locates the minimizing start nor orders all pulse translations.

## Quantity and inputs

The horizon is 20, the population starts entirely in class 0, the baseline repair rate is zero, and each pulse has height 1/10 and width 10. Set n=5, ε=1/2, r=4/5, g=13/10, and U=1/100. All numerical inputs use exact rationals.

A parent of type j contributes to class k at rate R A[k,j], where A[k,j] = r^j binom(n−j,k−j) U^(k−j) (1−U)^(n−k) for j≤k and zero otherwise. R = ε (Σ g^j f_j)/(Σ r^j f_j). Repair moves a cell down one class at rate k h, and death removes it at rate ε g^k. The integrated coordinate is C' = R(A[2,0] f0 + A[2,1] f1), C(0)=0. The result below is 100 times the difference in C.

## Error bound

The verifier eliminates f0 by mass conservation and evaluates R as ε plus ε times (Σ_{j≥1}(g^j−r^j)f_j)/(1+Σ_{j≥1}(r^j−1)f_j). The endpoint state of each step is a vector of Arb balls enclosing the exact solution. Each pulse edge is a step boundary.

1. Enlarge each incoming state ball by a radius of 1/100. Enclose the vector field everywhere in this box and verify that the absolute movement in each coordinate over the step is strictly less than 1/100. A first-exit argument then encloses the whole trajectory in the box. The division used in the feedback checks positivity of the denominator throughout the box.
2. Compute normalized time derivatives recursively, using ordinary Taylor coefficient products and division for the ratio. Evaluate coefficients up to order p−1 on the incoming state balls. Enclose coefficient p on the whole trajectory box. Taylor's theorem gives the endpoint polynomial with this final coefficient as its rigorous remainder. No step crosses a rate discontinuity.
3. Propagate the outward-rounded balls over all three phases. Subtract the two final entry balls and check the resulting interval against exact rational endpoints. This includes input, rounding, propagation and truncation errors.

## Running the checks

Install python-flint 0.9.0 for Python 3. Run:

    python certify.py

The default run uses 192-bit working precision and order 24. It uses 80, 160 and 80 steps on the respective phases. A second run uses order 28, 96, 192 and 96 steps and higher precision. With BootLoops cloned next to this folder, run:

    PYTHONPATH=../bootloops/tools/baller python bootloops_check.py

This uses Baller to verify its pinned components and check the precision of the returned ball. The ODE stepper and the remainder proof are specific to this model. Both runs use the same recurrence. Tested with BootLoops commit 95dfb7251f00d05a1c5a5184bde1a2ce5ebad270.

The stronger enclosure implies

    1.86492453e−7 < 100(C_centered − C_shifted) < 1.86492454e−7.

The separate unscaled six-frequency floating-point calculation from the manuscript review agrees to the precision expected for a difference of nearly equal totals. The small absolute effect is mathematically decisive for exact optimality; the bound provides no empirical estimate of biological effect size.

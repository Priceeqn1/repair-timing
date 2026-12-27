"""Validate the ten-unit marker and two-lesion birth contrasts in Section 7.1.

Run with python-flint as in certify_selection.py. All rounding checks use
strict interval comparisons, with no input from previously computed CSVs.
"""
from pathlib import Path
import csv
from flint import arb, ctx
from certify_selection import N, Phase, q


class MarkerPhase(Phase):
    """Append direct births and marked-locus exposure to the original state."""
    def __init__(self, repair, rho, gamma, U):
        super().__init__(repair, rho, gamma, U)
        # The total entry row has constant term M_02. Direct entry alone
        # has flux R M_02 f_0, where f_0 = 1 - sum(f_1,...,f_5).
        m02 = self.source[N]
        self.source.append(m02)
        self.birth.append([-m02] * N)

    def jet(self, state, order):
        coeff = super().jet(state, order)
        # I' = z, so coefficient j of I is coefficient (j-1) of z divided by j.
        # This also augments the first-exit test and the interval remainder.
        for j in range(1, order + 1):
            moment = sum(k * v for k, v in enumerate(coeff[j-1][:N], 1))
            coeff[j].append(moment / (N*j))
        return coeff


def integrate(u, r, g, start):
    # Schedule boundaries fall on the 1/20 time grid. The initial state is e_0.
    rho, gamma, U = (q(x, 100) for x in (r, g, u))
    y = [arb(0) for _ in range(N + 3)]
    for duration, h in [(start, q(0)), (10, q(1, 10)), (10-start, q(0))]:
        phase = MarkerPhase(h, rho, gamma, U)
        for _ in range(20 * duration):
            y = phase.step(y, q(1, 20), 22)
    total, direct, exposure = y[N:]
    if not (total > direct > 0 and exposure > 0):
        raise ArithmeticError("Unresolved birth or exposure integral")
    return exposure, total, direct


def check(x, target, scale):
    """Certify rounding to target/scale using exact rational half-unit bounds."""
    lo, hi = q(2*target-1, 2*scale), q(2*target+1, 2*scale)
    if not lo < x < hi:
        raise ArithmeticError(f"{x} does not certify {target}/{scale}")


def main():
    ctx.prec = 192
    rows = []
    for u, targets in [(1, (42, 95)), (5, (43, 90))]:
        values = []
        for (r, g), target in zip([(80, 130), (95, 105)], targets):
            ic, ec, dc = integrate(u, r, g, 5)
            il, el, dl = integrate(u, r, g, 10)
            marker = 100 * (il - ic) / ic
            excess = 100 * (el - ec) / ec
            # Both routes use the same total centered denominator in each population.
            direct = 100 * (dl - dc) / ec
            sequential = 100 * ((el - dl) - (ec - dc)) / ec
            check(marker, target, 10)
            if not (excess > 0 and direct < 0 < sequential):
                raise ArithmeticError("Unexpected sign")
            values.append((marker, excess, direct, sequential))
            row = [ic, il, marker, 10000*ec, 10000*el, excess, direct, sequential]
            rows.append([u/100, r/100, g/100] + [format(float(x.mid()), '.12g') for x in row])
            print(f"U={u}/100, rho={r}/100, gamma={g}/100: marker % {marker.str(9)}, "
                  f"birth % {excess.str(9)}")
            if (u, r) == (1, 80):
                # Three estimates per 10,000 cells, in the order used in Section 7.1.
                a, h = q(1, 4), q(1, 10)
                def G(c, t):
                    return (1 - (-c*t).exp()) / c
                gap_J = h * G(a+h, 10) * G(a, 5)**2
                eps, rho, U = q(1, 2), q(r, 100), q(u, 100)
                factor = 10000 * N * (N-1) * eps * rho * U
                predictions = (factor * eps * U * gap_J, factor * (il-ic), 10000*(el-ec))
                for x, cents in zip(predictions, [903, 908, 839]):
                    check(x, cents, 100)
                print("Scalar prediction, marker estimate, full excess per 10,000 cells:",
                      *(x.str(10) for x in predictions))
        strong, weak = values
        if not (weak[0] > strong[0] > 0 and
                (weak[1] > strong[1] if u == 1 else weak[1] < strong[1])):
            raise ArithmeticError("Ordering not certified")
        if u == 5:
            differences = [w - s for s, w in zip(strong[1:], weak[1:])]
            for x, hundredths in zip(differences, [-29, -64, 35]):
                check(x, hundredths, 100)
            print("Weaker minus stronger in percentage points (total, direct, sequential):",
                  *(x.str(9) for x in differences))
    with Path(__file__).with_suffix(".csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["U", "rho", "gamma", "center_I", "late_I", "marker_excess_pct",
                         "center_births", "late_births", "birth_excess_pct", "direct_pp",
                         "sequential_pp"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()

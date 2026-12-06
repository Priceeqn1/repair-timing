"""Reproduce the matched genome-wide input comparison and its LaTeX table."""
from math import isclose
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import binom, poisson

from pulse_table import EPSILON, T, ZETA_RHO, ZETA_GAMMA

MEAN = 0.05
PULSE_WIDTH = 10.0
PULSE_HEIGHT = 0.1
OUTPUT = Path(__file__).resolve().parents[1] / "tables" / "poisson-values.tex"


def integrate(depth, *, finite_loci, start, method, tolerance):
    classes = np.arange(depth + 1)
    fertility = ZETA_RHO**classes
    mortality = ZETA_GAMMA**classes
    births = np.zeros((depth + 1, depth + 1))
    for parent in classes:
        increments = classes[parent:] - parent
        if finite_loci:
            law = binom.pmf(increments, depth-parent, MEAN/depth)
        else:
            law = poisson.pmf(increments, MEAN)
            law[-1] += poisson.sf(depth-parent, MEAN)
        births[parent:, parent] = fertility[parent] * law

    state = np.zeros(depth + 2)
    state[0] = 1
    for left, right, repair in [(0, start, 0), (start, start+PULSE_WIDTH, PULSE_HEIGHT),
                                (start+PULSE_WIDTH, T, 0)]:
        if right == left:
            continue

        def rhs(time, augmented):
            freq = augmented[:-1]
            feedback = EPSILON * (mortality @ freq) / (fertility @ freq)
            change = feedback * (births @ freq) - (EPSILON*mortality + repair*classes)*freq
            change[:-1] += repair * classes[1:] * freq[1:]
            entry = feedback * (births[2, :2] @ freq[:2])
            return np.r_[change, entry]

        sol = solve_ivp(rhs, (left, right), state, method=method,
                        rtol=tolerance, atol=tolerance*1e-4)
        if not sol.success:
            raise RuntimeError(sol.message)
        state = sol.y[:, -1]
        assert isclose(state[:-1].sum(), 1, rel_tol=0, abs_tol=1e-10)
    return state


def main():
    rows = []
    for start in [0, 5, 10]:
        coarse = integrate(26, finite_loci=False, start=start, method="BDF", tolerance=3e-12)
        fine = integrate(32, finite_loci=False, start=start, method="Radau", tolerance=3e-13)
        np.testing.assert_allclose(100*coarse[[2, -1]], 100*fine[[2, -1]], atol=1e-8, rtol=0)
        rows.append(100*fine[[2, -1]])
        if start == 5:
            reference = fine[:-1]
            coarse_reference = coarse[:-1]

    lines = []
    for label, values in zip(("Early", "Center", "Late"), rows):
        for observable, value in zip(("Census", "Entry"), values):
            lines.append(r"\newcommand{\pois" + label + observable + "}{" + f"{value:.6f}" + "}")

    for n, label in [(5, "Five"), (10, "Ten"), (20, "Twenty")]:
        finite = integrate(n, finite_loci=True, start=5, method="Radau", tolerance=3e-13)[:-1]
        def discrepancy(target):
            delta = np.pad(finite, (0, len(target)-len(finite))) - target
            return np.abs(delta) @ (ZETA_GAMMA**np.arange(len(target)))
        error = discrepancy(reference)
        assert abs(error - discrepancy(coarse_reference)) < 1e-9
        lines.append(r"\newcommand{\poisError" + label + "}{" + f"{error:.6f}" + "}")
    OUTPUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

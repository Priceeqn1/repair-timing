"""Reproduce the five-locus comparison in the manuscript.

Run python numerics/pulse_table.py from the project root (NumPy and SciPy).
The generated LaTeX values are already included for compilation in Overleaf.
"""

from math import comb, expm1
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar


N = 5
T = 20.0
EPSILON = 0.5
ZETA_RHO = 0.8
ZETA_GAMMA = 1.3
U = 0.01
BUDGET = 1.0
CAP = 0.1
OUTPUT = Path(__file__).resolve().parents[1] / "tables" / "pulse-values.tex"


def pulse_states(mutation, start, width, height, method, all_classes=False):
    """Return scaled class frequencies and scaled cumulative class-2 entry.

    At mutation=0 this integrates the limiting coefficient system. For positive
    mutation, multiplying component k by binom(n,k)*mutation**k recovers f_k;
    the entry state uses the same scaling as class 2.
    """
    k = np.arange(N + 1)
    r = ZETA_RHO**k
    g = ZETA_GAMMA**k
    weights = np.array([comb(N, j) * mutation**j for j in range(N + 1)])
    birth_matrix = np.array(
        [[comb(i, j) * r[j] if j <= i else 0.0 for j in range(N + 1)]
         for i in range(N + 1)]
    )
    state = np.zeros(N + 2)
    state[0] = 1.0

    for left, right, repair in (
        (0.0, start, 0.0),
        (start, start + width, height),
        (start + width, T, 0.0),
    ):
        if right <= left:
            continue

        def rates(time, augmented):
            classes = augmented[:-1]
            frequencies = weights * classes
            feedback = EPSILON * (g @ frequencies) / (r @ frequencies)
            birth_scale = feedback * (1 - mutation)**(N - k)
            deriv = birth_scale * (birth_matrix @ classes)
            deriv -= (EPSILON * g + k * repair) * classes
            deriv[:-1] += mutation * (N - k[:-1]) * repair * classes[1:]
            entry = birth_scale[2] * (classes[0] + 2 * r[1] * classes[1])
            return np.r_[deriv, entry]

        solution = solve_ivp(
            rates, (left, right), state, method=method, rtol=1e-12, atol=2e-14
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        np.testing.assert_allclose(
            weights @ solution.y[:-1], 1.0, rtol=0, atol=2e-11
        )
        state = solution.y[:, -1]
    return state if all_classes else state[[2, -1]]


def compare(mutation, start, width, height, all_classes=False):
    explicit = pulse_states(mutation, start, width, height, "DOP853", all_classes)
    implicit = pulse_states(mutation, start, width, height, "Radau", all_classes)
    np.testing.assert_allclose(explicit, implicit, rtol=2e-10, atol=2e-11)
    return explicit


def sufficient_threshold(center, late):
    """Evaluate the class and entry bounds for q=1 and zero background repair."""
    eta_bar = 0.01
    r = ZETA_RHO ** np.arange(N + 1)
    g = ZETA_GAMMA ** np.arange(N + 1)
    depletion = EPSILON * (g - r)
    kernel_bound = np.r_[T, np.minimum(T, 1 / depletion[1:])]
    birth = np.array([[comb(k, j) * r[j] if j <= k else 0
                       for j in range(N + 1)] for k in range(N + 1)])
    upper = np.ones(N + 1)
    for k in range(1, N + 1):
        upper[k] = kernel_bound[k] * EPSILON * (birth[k, :k] @ upper[:k])
    tube = upper + 1
    feedback_error = EPSILON / r[N] * sum(
        comb(N, j) * eta_bar**(j-1) * (g[j]-r[j]) * tube[j]
        for j in range(1, N + 1))
    k = np.arange(N + 1)
    prefactor_error = feedback_error + EPSILON * (N-k)
    forcing = prefactor_error * (birth @ tube) + (N-k) * CAP * np.r_[tube[1:], 0]
    errors = np.empty(N + 1)
    for k in range(N + 1):
        errors[k] = kernel_bound[k] * (forcing[k] + EPSILON * (birth[k, :k] @ errors[:k]))
    entry_error = T * (prefactor_error[2] * (tube[0] + 2*r[1]*tube[1])
                       + EPSILON * (errors[0] + 2*r[1]*errors[1]))
    gaps = center[1:-1] - late[1:-1]
    entry_gap = late[-1] - center[-1]
    assert min(gaps) > 0 and entry_gap > 0
    return min(eta_bar, 1/(1+max(errors)), min(gaps/(2*errors[1:])),
               entry_gap/(2*entry_error))


def main():
    a = EPSILON * (ZETA_GAMMA - ZETA_RHO)
    # This rearrangement of the budget equation is regular at c=0.
    c = brentq(lambda t: a * (T - 2*t) - BUDGET * expm1(a*t), 0.0, T/2)
    free_height = a / expm1(a*c)
    center_height = min(CAP, free_height)
    center_width = BUDGET / center_height
    late_width = BUDGET / CAP
    early = (0.0, late_width, CAP)
    centered = ((T - center_width)/2, center_width, center_height)
    terminal = (T - late_width, late_width, CAP)
    per_hundred = 100 * comb(N, 2) * U**2
    first = per_hundred * compare(U, *early)
    center = per_hundred * compare(U, *centered)
    late = per_hundred * compare(U, *terminal)
    early_limit = compare(0.0, *early)
    center_all = compare(0.0, *centered, all_classes=True)
    center_limit = center_all[[2, -1]]
    late_all = compare(0.0, *terminal, all_classes=True)
    late_limit = late_all[[2, -1]]
    print("Sufficient threshold at the original cap:", sufficient_threshold(center_all, late_all))
    np.testing.assert_allclose(early_limit[1], late_limit[1], rtol=2e-10, atol=2e-11)
    values = {
        "earlyOccupancyValue": first[0],
        "earlyEntryValue": first[1],
        "centerOccupancyValue": center[0],
        "lateOccupancyValue": late[0],
        "centerEntryValue": center[1],
        "lateEntryValue": late[1],
    }
    for label, cap in [("Low", 0.07), ("High", 0.2)]:
        height = min(cap, free_height)
        width = BUDGET / height
        centered_case = compare(U, (T-width)/2, width, height)
        terminal_width = BUDGET / cap
        terminal_case = compare(U, T-terminal_width, terminal_width, cap)
        assert terminal_case[0] < centered_case[0] and centered_case[1] < terminal_case[1]
        values["regime"+label+"CensusRatio"] = terminal_case[0] / centered_case[0]
        values["regime"+label+"EntryRatio"] = centered_case[1] / terminal_case[1]
    definitions = [
        "\\newcommand{\\" + key + "}{" + f"{value:.4f}" + "}"
        for key, value in values.items()
    ]
    OUTPUT.write_text("\n".join(definitions) + "\n", encoding="utf-8")
    shifted = per_hundred * compare(U, centered[0] + 0.008, center_width, center_height)
    print("Centered minus shifted entries per 100 cells:", center[1] - shifted[1])
    starts = []
    for method in ("DOP853", "Radau"):
        def entry_at(start):
            return pulse_states(U, start, center_width, center_height, method)[1]

        optimum = minimize_scalar(entry_at, bounds=(0.0, T - center_width),
                                  method="bounded", options={"xatol": 1e-8})
        if not optimum.success:
            raise RuntimeError(optimum.message)
        starts.append(optimum.x)
    np.testing.assert_allclose(starts, 5.0079, rtol=0, atol=0.00005)
    print("Numerically minimizing starts (DOP853, Radau):", *starts)
    print("Uncapped height and switch:", free_height, c)
    print("Full early minus late entries per 100 cells:", first[1] - late[1])
    print("Full occupancy late/center and entry center/late:",
          late[0] / center[0], center[1] / late[1])
    print("Leading ratios in the same order:",
          late_limit[0] / center_limit[0], center_limit[1] / late_limit[1])


if __name__ == "__main__":
    main()

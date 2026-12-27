"""Reproduce the one-marker and parental birth counts in Section 7."""
import numpy as np
from scipy.integrate import solve_ivp
from figures import n, U, T, eps, k, r, g, M, D


def calculate(start, method):
    # Integrate the full class model and two additional observables.
    y = np.zeros(n + 3)
    y[0] = 1
    for left, right, h in [(0, start, 0), (start, start+10, .1), (start+10, T, 0)]:
        if right <= left:
            continue
        def rhs(t, y):
            f = y[:n+1]
            births = eps * (g @ f)/(r @ f) * r * f
            return np.r_[births @ M - eps*g*f + h*(D @ f), k @ f/n, births[1]]
        sol = solve_ivp(rhs, (left, right), y, method=method, rtol=1e-12, atol=1e-15)
        assert sol.success
        y = sol.y[:, -1]
        assert abs(y[:n+1].sum()-1) < 1e-10
    return np.array([100*(k @ y[:n+1])/n, y[-2], 10000*y[-1]])


if __name__ == '__main__':
    values = np.array([calculate(s, 'DOP853') for s in (5, 10)])
    np.testing.assert_allclose(values, [calculate(s, 'Radau') for s in (5, 10)], rtol=1e-9)
    for label, row in zip(('Centered', 'Late'), values):
        print(f'{label}: endpoint={row[0]:.8f}%, integral={row[1]:.8f}, parental births per 10000 cells={row[2]:.8f}')
    np.testing.assert_allclose(values[:,0], [1.84,1.44], atol=.005, rtol=0)
    np.testing.assert_allclose(values[:,1], [.269,.280], atol=.0005, rtol=0)
    np.testing.assert_allclose(values[:,2], [5220,5440], atol=5, rtol=0)
    print(f'Conditional second-hit probability: {100*M[1,2]:.8f}%')

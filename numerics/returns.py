"""Figure SM2: measure returns from two lesions to one and compare birth counts."""
from math import comb
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp

def measure(U, duration, rho, gamma, late, method):
    n, T, eps = 5, 20., .5
    k = np.arange(n+1)
    r, g = rho**k, gamma**k
    M = np.array([[comb(n-j, i-j)*U**(i-j)*(1-U)**(n-i) if i>=j else 0.
                   for i in k] for j in k])
    start = (T-duration)/(1 if late else 2)
    # Population frequencies, the number of 2 -> 1 repairs and qualifying births.
    y = np.zeros(n+3)
    y[0] = 1.
    for L, h in [(start,0.), (duration,1/duration), (T-start-duration,0.)]:
        if not L: continue
        if h: at_start = y[2]
        def rhs(t, y):
            f = y[:n+1]
            births = eps*(g@f)/(r@f)*r*f
            v = h*k*f
            df = M.T@births - eps*g*f - v
            df[:-1] += v[1:]
            return np.r_[df, v[2], births[:2]@M[:2,2]]
        sol = solve_ivp(rhs, (0,L), y, method=method, rtol=1.e-11, atol=1.e-14)
        assert sol.success
        y = sol.y[:,-1]
        assert abs(y[:n+1].sum()-1)<1.e-10 and y.min()>-1.e-12
    return 10000*np.array([at_start, y[-2], y[-1]])

def main():
    here = Path(__file__).resolve().parent
    with (here/'selection.csv').open() as f:
        selected = [r for r in csv.DictReader(f) if float(r['U']) == .05]
    assert len(selected)==4
    with (here/'returns.csv').open('w', newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['U','duration','rho','gamma','center_two_at_start',
                         'center_returns','center_births','late_two_at_start',
                         'late_returns','late_births','late_minus_center_births'])
        for row in selected:
            args = [float(row[k]) for k in ('U','duration','rho','gamma')]
            def run(method):
                return np.array([measure(*args, late, method) for late in (False,True)])
            values = run('DOP853')
            np.testing.assert_allclose(values,run('Radau'),rtol=1.e-8)
            np.testing.assert_allclose(values[:,2],list(map(float,
                [row['center_births'],row['late_births']])),rtol=1.e-8)
            writer.writerow([format(x,'.12g') for x in
                             [*args,*values.flatten(),values[1,2]-values[0,2]]])
    print((here/'returns.csv').read_text(),end='')

if __name__=='__main__':
    main()

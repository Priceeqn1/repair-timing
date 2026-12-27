# Repair timing, v29 | Numerical replication

All counts come from deterministic model calculations. No external data are needed.
With Python 3.12 (tested on 3.12.16), run these commands in this directory, preferably in a fresh virtual environment.

    python -m pip install -r requirements.txt
    python reproduce.py

The driver runs the following scripts in order. It overwrites six CSV files and writes the four plots as PDFs next to the scripts. To update Overleaf, replace the matching plot PDFs alongside main.tex. Python does not require TeX.

- figures.py generates placement.pdf, trajectories.pdf and caps.pdf (Figures 1–3). It checks population mass and birth probabilities and compares two ODE solvers for three pulse placements.
- selection.py generates selection.pdf (Figure SM2). Both populations receive the same pulse within each panel. The open circles show the limiting formula.
- returns.py integrates the rate of repair from two lesions to one for the high-input examples in Figure SM2. It compares DOP853 and Radau and verifies both birth counts against selection.csv.
- threshold.py computes the sufficient threshold for the comparison of two fixed schedules in Corollary 5.3. It does not give the threshold for the global results in Section 6.
- poisson_limit.py writes the many-locus comparison to poisson-values.txt. The first six reference values in poisson-values.txt are per 100 cells. Multiply them by 100 to compare with the manuscript counts per 10,000.
- certify_shift.py checks the displacement of the centered pulse in Supplement SM4.2. Its output is per 100 cells.
- certify_selection.py checks the eight marked percentages and the four inequalities between populations in Figure SM2 using interval arithmetic. The driver compares the certificate with expected.txt. The lines connecting the plotted points are numerical illustrations.
- one_marker.py integrates the full five-locus model and checks the endpoint marker prevalence, cumulative marker exposure and births to singly impaired parents for centered and late pulses. It compares DOP853 and Radau and checks the rounded values in Section 7.
- one_marker_selection.py extends the interval integration in certify_selection.py to track cumulative marker exposure and direct births for the ten-unit pulse. It verifies the four reported exposure percentages, the ordering at each of the two inputs, and the route contributions to the change in the birth percentage. Run it with `python one_marker_selection.py` from this directory. It generates one_marker_selection.csv without reading any existing CSV.

- raw_series.py assembles Taylor coefficients of the unnormalized count from the population equations. It uses population.py for rational polynomials and Arb for interval matrix exponentials. See raw_series.txt.
- displacement.py checks the general closed formula, the adjoint representation and the Taylor coefficients. It includes cases with and without background repair, with both signs of the return coefficient and with a vanishing return coefficient. See displacement.txt.
- certify_critical.py uses only the Python standard library and population.py to bound the second-order shift and sixth-order cost coefficient for three loci. Its exact rational bounds are in critical.txt.
- compare_shifts.py uses certify_selection.py for bounds on the differences between specified schedules at U = 0.01. It also locates nearby stationary starts numerically by differentiating the three flows with a complex step. See compare_shifts.txt. The finite-input calculations do not establish global optimality.

The four new text files record representative output. Interval endpoints in the last printed digits may vary across environments. The scripts test enclosures internally. For standalone evaluation, run each script from this directory with Python. The full driver writes the new results to standard output and leaves the text references intact.

## Reading the CSV files

Counts are per 10,000 cells. A qualifying birth has an offspring with exactly two lesions and a parent with zero (direct) or one (sequential). The two components sum to the birth count up to rounding. The census counts all cells with exactly two lesions at sampling.

- placement.csv covers 201 pulse starts, with height 0.1 and duration 10.
- trajectories.csv follows the centered and late schedules over 801 times. Figure 2 plots late minus centered.
- caps.csv compares schedules across 101 repair caps. Above the transition near 0.10014 the schedules have different durations.
- selection.csv holds duration fixed within each comparison, either 10 or 5. The percentage is 100 times (late births minus centered births) divided by centered births. At U = 0 both counts vanish and the percentage field gives the analytic limit from positive U.
- returns.csv reports the census of cells carrying exactly two lesions at the start of each pulse, cumulative two-to-one repair transitions during that pulse, and qualifying births over the entire observation period, all per 10,000 cells. A cell can contribute more than once. These are numerical diagnostics, separate from the interval bounds on birth percentages.
- one_marker_selection.csv reports the midpoints of the interval enclosures to 12 significant digits. The two I columns are cumulative fractions in model time units. Each percentage divides the late-minus-centered difference by its own centered value. Both route contributions (direct_pp and sequential_pp) divide by the same total centered birth count within a population and are expressed in percentage points. They sum to birth_excess_pct up to rounding.

## The three birth contrasts in Section 7.1

For the stronger selection parameters and U = 0.01, all three values are per 10,000 cells. The scalar calculation uses the leading exposure difference from equation (13) in the leading term of equation (23), giving 9.03. Using the full, unrounded exposure difference in that same term gives 9.08. The direct evaluation of both routes in equation (4) gives 8.39. The script checks each rounding using intervals before writing the CSV.

The CSV precision facilitates numerical comparisons. It does not represent the precision of an experiment. The rates, durations and probability grid are specified in the scripts. Figure SM1 is a model diagram drawn directly by LaTeX.

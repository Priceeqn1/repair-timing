# Repair timing in damage-structured populations

Reproducibility code for Ben Hardisty, *When does the timing of repair matter? A transport equation for damage-structured populations*, manuscript v12. All results use model-generated data. Each simulation starts from the parameters in the corresponding script.

## Reproduce the paper

From the repository root, use Python 3.12 and run:

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

On Windows, activate the virtual environment with `.venv\Scripts\activate`. Run from a fresh checkout to compare against the committed reference tables. The runner regenerates the LaTeX values for Tables 1, 2 and 4 in `tables/`, compares them with the starting files, and prints the Table 3 contributions, numerical estimates, interval certificates and symbolic checks. The GitHub Actions workflow runs the same command on pushes and pull requests and checks for changes to the committed table values.

| Manuscript result | Standalone command | What to compare |
|---|---|---|
| Tables 1–2, five-locus comparisons | `python numerics/pulse_table.py` | Terminal repair gives 34.4% fewer two-hit cells at census than centered repair. Centered repair gives 2.75% fewer births into class 2 from below than terminal repair. |
| Section 6.1, best translation at finite input | Same command | DOP853 and Radau give a minimizing pulse start near 5.0079 for the five-locus example at per-locus input 0.01. |
| Table 3, feedback and repair return | `python mechanism/mechanism.py` | At mortality factors 1.21 and 1.30 the adjacent-locus slopes round to −0.456650 and +0.035127. |
| Table 4, Poisson comparison | `python numerics/poisson_limit.py` | At genome-wide input 0.05 the two schedule comparisons give reductions of 33.8% and 2.67%, respectively. |
| Section 6, strict finite-input comparison | `python validated_pulse/certify.py` | Moving the start from 5 to 5.008 saves between 1.86492453 × 10⁻⁷ and 1.86492454 × 10⁻⁷ qualifying births per 100 cells. |
| Appendix E, mortality crossing | `python mortality_crossing/certify_crossing.py` | The unique crossing on [1.21, 1.30] lies between 1.292102191403424 and 1.292102191403426. |

The pulse comparison and mortality bracket use outward-rounded interval arithmetic. The estimate of the minimizing start comes from numerical optimization over translations of the prescribed pulse. The mathematical derivations and algorithm details accompany the scripts in each subdirectory.

## Optional BootLoops checks

For a second evaluation of the mortality bracket and a second integration of the nonlinear pulse comparison, use the tested BootLoops revision:

```sh
git clone https://github.com/BootLoops-ai/bootloops ../bootloops
git -C ../bootloops checkout 95dfb7251f00d05a1c5a5184bde1a2ce5ebad270
python reproduce.py --bootloops ../bootloops
```

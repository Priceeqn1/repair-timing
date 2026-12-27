# Optimal timing of repair in a population with inherited damage

Ben Hardisty · Software v1.0.0 · Manuscript v29

This software reproduces the numerical results for a population with heritable, repairable damage. The two objectives count different events. One counts cells carrying two lesions at sampling. The other counts births into the two-lesion class from parents with fewer lesions.

## Reproduce the results

Use Python 3.12. No external data or TeX installation is required.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

On Windows, activate the environment with `.venv\Scripts\activate`. The runner verifies the SHA-256 checksums of the 30 files in [numerics](numerics/), then runs all 13 calculations in a temporary directory without preloading the six CSV files or the Poisson results. It compares regenerated values with the references and copies the checked results and four figure PDFs to `build/`. The reference files stay unchanged.

Run `python reproduce.py --check-only` to check the files without installing scientific packages. For identical CSV and Poisson file bytes, use `python reproduce.py --strict`. The default comparison permits relative and absolute tolerances of 1e-9 for CSV numbers to accommodate differences in floating-point calculations. The interval checks inside the scripts apply in both reproduction modes. The PDF check in the runner verifies file structure at the beginning and end of each file. Plot bytes can vary with fonts and platform.

## Find a result

| Manuscript result | Calculation |
| --- | --- |
| Figures 1–3 and SM2 | `figures.py`, `selection.py` |
| Pulse displacement, exceptional locus count and fixed-start savings | `raw_series.py`, `displacement.py`, `certify_critical.py`, `certify_shift.py`, `compare_shifts.py` |
| Section 7.1 marker exposure and birth contrasts | `one_marker.py`, `one_marker_selection.py` |
| Selection, many-locus comparison and sufficient input threshold | `certify_selection.py`, `returns.py`, `poisson_limit.py`, `threshold.py` |

The [calculation guide](numerics/README.md) gives units, script dependencies and reference values. The interval checks at input 0.01 compare specified pulse starts. The nearby stationary starts are numerical estimates. Global optimality in the paper is a small-input theorem.

## Provenance and reuse

The files in `numerics/` are the contents of the v29 supplementary code archive, including its original driver. The [earlier implementation](https://github.com/Priceeqn1/repair-timing/tree/4077fae803ef72451727f6a85ba575ed5ef53217) accompanies manuscript v12. See [CITATION.cff](CITATION.cff) for citation metadata. The v29 software and bundled outputs are distributed under the [MIT License](LICENSE).

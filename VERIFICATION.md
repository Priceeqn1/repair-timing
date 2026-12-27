# Reproduction record for software v1.0.0

The 30 files in `numerics/` matched the contents of `Repair_Timing_v29_SIAM_Code.zip` and the numerical directory of the v29 Overleaf project. The SHA-256 of that original code ZIP is `dafea66c8bcd714e6890baec27f375c9eef0c3082e565104dec50da133c9774f`. Archives rebuilt by GitHub or Zenodo can have different ZIP checksums. Use the per-file manifest to compare their contents.

A clean Linux run used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and python-flint 0.9.0. All 13 scripts completed. The six regenerated CSV files (1,515 data rows) and Poisson values matched the references byte for byte. The four generated figure PDFs also matched the v29 print sources byte for byte in that environment.

| Figure source | SHA-256 in this run |
| --- | --- |
| placement.pdf | `2b2dd3bbce084a7d294c4ac246de8e1bfc51d1b6c39e97e4a41fdb5c3e67bf32` |
| trajectories.pdf | `2044ab38b56a7a35b2901ec48d18a213a2ae1eb179bc40153bcb9d09ba282348` |
| caps.pdf | `c4a1d266154cdf323c2396e50b89492fe051641244d90d7788b22add9e7d9ed5` |
| selection.pdf | `4d9b40de8704378e7bc641f86e9c4e0f600ca89e7d87071f429aff96a96bfd1d` |

The numerical tests include fixed-schedule interval enclosures, Taylor-coefficient comparisons, and the rational bounds for the exceptional three-locus example. This record documents reproduction of the supplied calculations. It does not establish global optimality at input 0.01 or provide independent peer review of the proofs.

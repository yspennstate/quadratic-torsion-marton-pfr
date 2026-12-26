# Explicit quadratic bounds in bounded-torsion entropic Freiman–Ruzsa theory

Zenodo: [doi:10.5281/zenodo.24738726](https://doi.org/10.5281/zenodo.24738726) (all versions).

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem.

## Abstract

We give explicit upper bounds for approximation by a subgroup in the entropic polynomial Freiman–Ruzsa theorem. For an abelian group annihilated by an integer m ≥ 2, the sum-doubling constant is less than 6.5m², and less than 5.125m² for odd m. A primary decomposition gives the stronger sum of prime-power contributions with logarithmic overhead. We prove the entropy inequalities, compact-minimizer argument, directed tree constructions, odd and even endgames, and coset-covering reduction. The local prime-power results always assume qG = 0. Exact radicals and directed decimal upper bounds are distinguished from ordinary approximations. The accompanying programs check finite identities, trees, and covering examples; they are not a formal proof of the universal theorems.

## Contents

- `main.tex`, [`main.pdf`](main.pdf): the paper.
- `code/run_checks.py`: runs the three programs below, then checks exactly the two rounded decimals that fail to be upper bounds, the repaired bounds C_d(3) < 24.6777 and C_σ(4) < 57.3594, and the Z/4Z scope counterexample. It writes `code/audit/verification.json`.
- `code/audit/pfr_checks.py`: 40,394 finite cases of the entropy identities and inequalities; 436 identities are checked exactly as rational combinations of logarithms of integers, and the inequalities are evaluated at 65 digits.
- `code/audit/torsion_constants.py`: tree costs and constants for all 333 prime powers at most 2000, the dilation recurrences to 4096, and the primary-splitting constants for every m ≤ 2000 and m = 2310, compared with `code/data/constants_table.md`.
- `code/audit/covering_checks.py`: 1,411 nonempty sets and 6,073 set/subgroup pairs in nine small groups for the covering reduction.
- `code/data/constants_table.md`: the constants, which `torsion_constants.py` recomputes entry by entry.
- `code/audit/*_run.log`, `code/audit/*_results.json`: the output of the last run.

## Running the checks

```
cd code
pip install -r requirements.txt
python run_checks.py
```

A full run takes from one to ten minutes, almost all of it in `pfr_checks.py`. These checks are finite: the theorems themselves rest on the proofs in the paper.

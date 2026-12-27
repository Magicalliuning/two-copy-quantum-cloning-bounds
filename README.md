# A Unit Coefficient for Single Bell Failures and a Certified Obstruction to Endpoint-Dropping Bounds in Two-Copy Quantum Cloning

Author: **Liuning Peng** ([ORCID 0009-0004-2819-1782](https://orcid.org/0009-0004-2819-1782))

## Summary

For two-copy parallel repetition of the quantum cloning game in Bell dimension $d \ge 2$ (whose exact asymptotic value remains open inside the Naig–Fenner interval), this paper combines:

1. **Single-failure coefficient bound**: Reduces the coefficient on single failed standard Bell tests to $(80d + 206)/(183d) \le 1$ (supported by `scripts/Average.lean` and `scripts/Triangle.ts`).
2. **Certified exact-rational obstruction**: Refutes endpoint-dropping bounds via an exact rational Cayley single-gate witness establishing $c_2 > 161/100{,}000$, explicitly separating the floating-point search seed (`0.574021`) from the exact rational witness (`0.574011`).

## Contents

- `paper/main.pdf`, `paper/main.tex` — Manuscript (v2)
- `scripts/` — `Average.lean`, `Average.lean.replay.log`, `Triangle.ts`, `verify_256_ce.py`, `verify_r4gv_ce.py`, `verify_tamper_r4gv.py`, `r4gv_ce_data.json`, and `audit_main_tex.py`

## AI-Assistance Disclosure

AI assistants contributed to script implementation, Lean verification, and manuscript editing/review. No AI system is credited as an author.

## License

MIT License — see `LICENSE`.

## 2026-12-27 Progress Update (`structural_progress_20261227/`)

The general inequality $f = r + 4\gamma v \le s_2$ remains **OPEN** (no `n_neg = 0` counterexample found). Verified partial theorems added:
- **Projection transmission theorem:** for any finite-dimensional real or complex gate with $K^* K$ a projection, $f + 0.17805 m_0 \le s_2$ (equality iff $m_0 = 0$ direct sums of 3D blocks with singular-value ratio $1 : 1 : 2/s_2$).
- **General upper bound for gates without private sign flips** in the stated setting is $f \le 5.2140491$.
- **Sparse permutation-update bug fix:** resolved transpose error (504/550 failures $\to$ 0 failures).

See the [structural report](structural_progress_20261227/docs/RESULT.md) and [equality analysis](structural_progress_20261227/docs/DENSE_EQUALITY.md). The snapshot contains the source and reports. Some referenced run logs and numerical tables belong to the full offline package.

Check the files distributed in this update with `(cd structural_progress_20261227 && shasum -a 256 -c SHA256SUMS.txt)`.

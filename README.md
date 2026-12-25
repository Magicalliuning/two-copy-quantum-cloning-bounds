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

#!/usr/bin/env python3
"""5 adversarial negative-control tamper tests for verify_r4gv_ce.py (Paper 02, Gate 1)."""
from __future__ import annotations

import copy
import json
import pathlib
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((HERE / "r4gv_ce_data.json").read_text())
VERIFIER = (HERE / "verify_r4gv_ce.py").read_text()


def run_on(payload: dict) -> subprocess.CompletedProcess:
    with tempfile.TemporaryDirectory() as td:
        p = pathlib.Path(td)
        (p / "r4gv_ce_data.json").write_text(json.dumps(payload))
        (p / "verify_r4gv_ce.py").write_text(VERIFIER)
        return subprocess.run(
            [sys.executable, str(p / "verify_r4gv_ce.py")],
            capture_output=True,
            text=True,
            check=False,
        )


def main() -> None:
    # Sanity: unmodified must PASS
    ok = run_on(DATA)
    assert ok.returncode == 0, f"unmodified failed: {ok.stderr}"
    print("[PASS] unmodified r4gv_ce_data.json accepted")

    # 1. Flip sign of one off-diagonal entry of G (breaks skew-symmetry)
    t1 = copy.deepcopy(DATA)
    t1["G_int"][0][1] = -t1["G_int"][0][1]

    # 2. Break symmetry of X
    t2 = copy.deepcopy(DATA)
    t2["X_int"][0][1] += 1

    # 3. Zero out X (degenerate zero matrix)
    t3 = copy.deepcopy(DATA)
    t3["X_int"] = [[0] * 4 for _ in range(4)]

    # 4. Zero out G (A = I_8, trivial identity gate, cannot violate r + 4gv <= s_2)
    t4 = copy.deepcopy(DATA)
    t4["G_int"] = [[0] * 8 for _ in range(8)]

    # 5. Disable negative sign (n_neg = 0, S = S_0 tensor I_2, no violation!)
    t5 = copy.deepcopy(DATA)
    t5["n_neg"] = 0

    tests = [
        ("flip G[0][1] sign (breaks skew-symmetry)", t1),
        ("break X symmetry (X[0][1] += 1)", t2),
        ("all-zero X matrix", t3),
        ("all-zero G matrix (A = I_8)", t4),
        ("set n_neg = 0 (S = S_0 tensor I_2)", t5),
    ]
    for name, payload in tests:
        res = run_on(payload)
        if res.returncode == 0:
            raise AssertionError(f"TAMPER NOT REJECTED: {name}")
        print(f"[TAMPER-REJECT PASS] {name} (exit={res.returncode})")
    print("ALL 5 TAMPER TESTS REJECTED AS REQUIRED")


if __name__ == "__main__":
    main()

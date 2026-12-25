#!/usr/bin/env python3
"""Independent pure-Python 256x256 game-matrix check for r4gv_ce_data.json (Paper 02).

Verifies:
  1. ||P_01 h_p - h_p|| ~ 1e-16 and ||P_10 h_q - h_q|| ~ 1e-16.
  2. Exact endpoint-remainder balance 8 N (W_col - w_2) + D_end = n (r + 4 gamma v - s_2).
  3. Full top eigenvalue W < w_2 of the 256x256 symmetric operator M = (P_a+P_b+P_p+P_q)/4
     via shifted 4D subspace iteration with Rayleigh-Ritz extraction.
"""
from __future__ import annotations

import fractions as fr
import json
import math
import pathlib
import random

F = fr.Fraction
HERE = pathlib.Path(__file__).resolve().parent


def solve_f(M, B):
    sz = len(M)
    a = [r[:] for r in M]
    b = [r[:] for r in B]
    for col in range(sz):
        piv = max(range(col, sz), key=lambda r: abs(a[r][col]))
        a[col], a[piv] = a[piv], a[col]
        b[col], b[piv] = b[piv], b[col]
        inv = F(1) / a[col][col]
        for r in range(col + 1, sz):
            fac = a[r][col] * inv
            if fac == 0:
                continue
            for j in range(col, sz):
                a[r][j] -= fac * a[col][j]
            for j in range(sz):
                b[r][j] -= fac * b[col][j]
    for col in range(sz - 1, -1, -1):
        inv = F(1) / a[col][col]
        for j in range(sz):
            b[col][j] = (b[col][j] - sum(a[col][r] * b[r][j] for r in range(col + 1, sz))) * inv
    return b


def main() -> None:
    data = json.loads((HERE / "r4gv_ce_data.json").read_text())
    n, m, dp, n_neg = 2 * data["m"], data["m"], data["dp"], data["n_neg"]
    G = [[F(data["G_int"][r][c], data["G_denom"]) for c in range(n)] for r in range(n)]
    X = [[float(F(data["X_int"][r][c], data["X_denom"])) for c in range(m)] for r in range(m)]
    I_f = [[F(1) if r == c else F(0) for c in range(n)] for r in range(n)]
    A_f = solve_f(
        [[I_f[r][c] - G[r][c] for c in range(n)] for r in range(n)],
        [[I_f[r][c] + G[r][c] for c in range(n)] for r in range(n)],
    )
    A = [[float(A_f[r][c]) for c in range(n)] for r in range(n)]
    U = [[[A[r][i * m + c] for c in range(m)] for r in range(n)] for i in range(2)]

    sp = [0] * n
    ss = [1.0] * n
    for q1 in range(2):
        for q2 in range(2):
            for e in range(dp):
                sp[q1 * m + q2 * dp + e] = q2 * m + q1 * dp + e
                ss[q1 * m + q2 * dp + e] = -1.0 if e < n_neg else 1.0
    SA = [[ss[sp[r]] * A[sp[r]][c] for c in range(n)] for r in range(n)]
    AT = [[A[c][r] for c in range(n)] for r in range(n)]
    SAT = [[SA[c][r] for c in range(n)] for r in range(n)]
    B_u = [[[ss[sp[r]] * U[i][sp[r]][c] for c in range(m)] for r in range(n)] for i in range(2)]

    N = 4 * n * n
    g00, g11, g01, g10 = [], [], [], []
    for eA in range(dp):
        for eB in range(dp):
            for f1 in range(2):
                for f2 in range(2):
                    g00.append(tuple(((k1 * 2 + k2) * n + (k1 * 2 + k2) * dp + eA) * n + (f1 * 2 + f2) * dp + eB for k1 in range(2) for k2 in range(2)))
                    g11.append(tuple(((k1 * 2 + k2) * n + (f1 * 2 + f2) * dp + eA) * n + (k1 * 2 + k2) * dp + eB for k1 in range(2) for k2 in range(2)))
    for fa in range(m):
        for fb in range(m):
            g01.append(tuple(((k1 * 2 + k2) * n + k1 * m + fa) * n + k2 * m + fb for k1 in range(2) for k2 in range(2)))
            g10.append(tuple(((k1 * 2 + k2) * n + k2 * m + fa) * n + k1 * m + fb for k1 in range(2) for k2 in range(2)))

    def proj_g(gs, v):
        o = [0.0] * N
        for a, b, c, d in gs:
            s = 0.25 * (v[a] + v[b] + v[c] + v[d])
            o[a] = o[b] = o[c] = o[d] = s
        return o

    def side_fast(M, side, v):
        o = [0.0] * N
        if side == 0:
            for r in range(4):
                rb = r * 64
                for b in range(8):
                    for a in range(8):
                        mr = M[a]
                        o[rb + a * 8 + b] = (
                            mr[0] * v[rb + b] + mr[1] * v[rb + 8 + b] + mr[2] * v[rb + 16 + b] + mr[3] * v[rb + 24 + b]
                            + mr[4] * v[rb + 32 + b] + mr[5] * v[rb + 40 + b] + mr[6] * v[rb + 48 + b] + mr[7] * v[rb + 56 + b]
                        )
        else:
            for r in range(4):
                rb = r * 64
                for a in range(8):
                    ab = rb + a * 8
                    v0, v1, v2, v3, v4, v5, v6, v7 = v[ab : ab + 8]
                    for b in range(8):
                        mr = M[b]
                        o[ab + b] = mr[0] * v0 + mr[1] * v1 + mr[2] * v2 + mr[3] * v3 + mr[4] * v4 + mr[5] * v5 + mr[6] * v6 + mr[7] * v7
        return o

    def apply_P01(v):
        return side_fast(A, 0, side_fast(SA, 1, proj_g(g01, side_fast(SAT, 1, side_fast(AT, 0, v)))))

    def apply_P10(v):
        return side_fast(SA, 0, side_fast(A, 1, proj_g(g10, side_fast(AT, 1, side_fast(SAT, 0, v)))))

    def apply_M(v):
        p00 = proj_g(g00, v)
        p11 = proj_g(g11, v)
        p01 = apply_P01(v)
        p10 = apply_P10(v)
        return [0.25 * (p00[i] + p11[i] + p01[i] + p10[i]) for i in range(N)]

    hp = [0.0] * N
    hq = [0.0] * N
    for i in range(2):
        for j in range(2):
            r = i * 2 + j
            for a in range(n):
                for b in range(n):
                    hp[(r * n + a) * n + b] = 0.5 * sum(U[i][a][fa] * X[fa][fb] * B_u[j][b][fb] for fa in range(m) for fb in range(m))
                    hq[(r * n + a) * n + b] = 0.5 * sum(B_u[j][a][fa] * X[fa][fb] * U[i][b][fb] for fa in range(m) for fb in range(m))
    e01 = math.sqrt(sum((apply_P01(hp)[k] - hp[k]) ** 2 for k in range(N)))
    e10 = math.sqrt(sum((apply_P10(hq)[k] - hq[k]) ** 2 for k in range(N)))
    assert e01 < 1e-14 and e10 < 1e-14

    def contract(psi, player: int):
        out = [0.0] * (4 * dp * dp)
        for o1 in range(2):
            for o2 in range(2):
                for eA in range(dp):
                    for eB in range(dp):
                        s = 0.0
                        for k1 in range(2):
                            for k2 in range(2):
                                a = (k1 * 2 + k2) * dp + eA if player == 0 else (o1 * 2 + o2) * dp + eA
                                b = (o1 * 2 + o2) * dp + eB if player == 0 else (k1 * 2 + k2) * dp + eB
                                s += psi[((k1 * 2 + k2) * n + a) * n + b]
                        out[((o1 * 2 + o2) * dp + eA) * dp + eB] = 0.5 * s
        return out

    def embed(y, player: int):
        psi = [0.0] * N
        for o1 in range(2):
            for o2 in range(2):
                for eA in range(dp):
                    for eB in range(dp):
                        val = 0.5 * y[((o1 * 2 + o2) * dp + eA) * dp + eB]
                        for k1 in range(2):
                            for k2 in range(2):
                                a = (k1 * 2 + k2) * dp + eA if player == 0 else (o1 * 2 + o2) * dp + eA
                                b = (o1 * 2 + o2) * dp + eB if player == 0 else (k1 * 2 + k2) * dp + eB
                                psi[((k1 * 2 + k2) * n + a) * n + b] += val
        return psi

    nn = 0.5 * (sum(x * x for x in hp) + sum(x * x for x in hq))
    Fap = [2 * x for x in contract(hp, 0)]
    Faq = [2 * x for x in contract(hq, 0)]
    Fbp = [2 * x for x in contract(hp, 1)]
    Fbq = [2 * x for x in contract(hq, 1)]
    Fa = [Fap[k] + Faq[k] for k in range(len(Fap))]
    Fb = [Fbp[k] + Fbq[k] for k in range(len(Fbp))]

    s_lo, s_hi = F(5197042, 10**6), F(5197043, 10**6)
    for _ in range(100):
        mid = (s_lo + s_hi) / 2
        if mid**3 - 2 * mid**2 - 17 * mid + 2 < 0:
            s_lo = mid
        else:
            s_hi = mid
    s2 = float(s_lo)
    gam = 4.0 / (s2 - 1.0)
    w2 = (4.0 + s2) / 16.0

    r_dir = 4.0 * sum(hp[k] * hq[k] for k in range(N)) / nn
    v_dir = sum(sum(x * x for x in vec) for vec in (Fap, Faq, Fbp, Fbq)) / (4.0 * nn)
    d_pq = 0.5 * gam * (sum((Fap[k] - Faq[k]) ** 2 for k in range(len(Fap))) + sum((Fbp[k] - Fbq[k]) ** 2 for k in range(len(Fbp)))) / nn
    d_ab = 0.5 * gam / (s2 + 1.0) * sum((Fa[k] - Fb[k]) ** 2 for k in range(len(Fa))) / nn
    det = s2 * s2 - 1.0
    ha = embed([2 * (s2 * Fa[k] + Fb[k]) / det for k in range(len(Fa))], 0)
    hb = embed([2 * (Fa[k] + s2 * Fb[k]) / det for k in range(len(Fb))], 1)
    Ncol = sum(sum(x * x for x in h) for h in (ha, hb, hp, hq))
    Wcol = sum((ha[k] + hb[k] + hp[k] + hq[k]) ** 2 for k in range(N)) / (4.0 * Ncol)
    bal = (8.0 * Ncol * (Wcol - w2) + (d_pq + d_ab) * nn) - nn * (r_dir + 4.0 * gam * v_dir - s2)
    assert abs(bal) < 1e-12

    def apply_M2s(v):
        mv = apply_M(v)
        w = [mv[i] - 0.25 * v[i] for i in range(N)]
        mw = apply_M(w)
        return [mw[i] - 0.25 * w[i] for i in range(N)]

    rng = random.Random(7)
    B = []
    for _ in range(4):
        v = [rng.gauss(0, 1) for _ in range(N)]
        nm = math.sqrt(sum(x * x for x in v))
        B.append([x / nm for x in v])

    def orth(Bs):
        Q = []
        for v in Bs:
            w = v[:]
            for q in Q:
                d = sum(q[i] * w[i] for i in range(N))
                w = [w[i] - d * q[i] for i in range(N)]
            nm = math.sqrt(sum(x * x for x in w))
            Q.append([x / nm for x in w])
        return Q

    for _ in range(250):
        B = orth([apply_M2s(v) for v in B])
    MB = [apply_M(v) for v in B]
    H = [[sum(B[i][k] * MB[j][k] for k in range(N)) for j in range(4)] for i in range(4)]
    V = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _ in range(50):
        for p in range(4):
            for q in range(p + 1, 4):
                if abs(H[p][q]) < 1e-16:
                    continue
                tau = (H[q][q] - H[p][p]) / (2 * H[p][q])
                t = (1.0 if tau >= 0 else -1.0) / (abs(tau) + math.sqrt(1 + tau * tau))
                c = 1 / math.sqrt(1 + t * t)
                s = t * c
                for k in range(4):
                    hp_, hq_ = H[k][p], H[k][q]
                    H[k][p], H[k][q] = c * hp_ - s * hq_, s * hp_ + c * hq_
                for k in range(4):
                    hp_, hq_ = H[p][k], H[q][k]
                    H[p][k], H[q][k] = c * hp_ - s * hq_, s * hp_ + c * hq_
                for k in range(4):
                    vp_, vq_ = V[k][p], V[k][q]
                    V[k][p], V[k][q] = c * vp_ - s * vq_, s * vp_ + c * vq_
    top_idx = max(range(4), key=lambda i: H[i][i])
    psi = [sum(V[j][top_idx] * B[j][k] for j in range(4)) for k in range(N)]
    mv = apply_M(psi)
    W_top = sum(psi[k] * mv[k] for k in range(N))
    res = math.sqrt(sum((mv[k] - W_top * psi[k]) ** 2 for k in range(N)))
    assert res < 1e-10 and W_top < w2

    def G_single(x1, x2, pos, v):
        o = [0.0] * N
        for r_o in range(2):
            for a1 in range(2):
                for a2 in range(2):
                    for b1 in range(2):
                        for b2 in range(2):
                            for eA in range(dp):
                                for eB in range(dp):
                                    if pos == 1:
                                        if (x1 == 0 and a1 != 0) or (x1 == 1 and b1 != 0):
                                            continue
                                        i0 = ((0 * 2 + r_o) * n + ((0 if x1 == 0 else a1) * 2 + a2) * dp + eA) * n + ((0 if x1 == 1 else b1) * 2 + b2) * dp + eB
                                        i1 = ((1 * 2 + r_o) * n + ((1 if x1 == 0 else a1) * 2 + a2) * dp + eA) * n + ((1 if x1 == 1 else b1) * 2 + b2) * dp + eB
                                    else:
                                        if (x2 == 0 and a2 != 0) or (x2 == 1 and b2 != 0):
                                            continue
                                        i0 = ((r_o * 2 + 0) * n + (a1 * 2 + (0 if x2 == 0 else a2)) * dp + eA) * n + (b1 * 2 + (0 if x2 == 1 else b2)) * dp + eB
                                        i1 = ((r_o * 2 + 1) * n + (a1 * 2 + (1 if x2 == 0 else a2)) * dp + eA) * n + (b1 * 2 + (1 if x2 == 1 else b2)) * dp + eB
                                    s = 0.5 * (v[i0] + v[i1])
                                    o[i0] = o[i1] = s
        return o

    hp_t, hq_t, ha_t, hb_t = apply_P01(psi), apply_P10(psi), proj_g(g00, psi), proj_g(g11, psi)
    N_t = sum(sum(x * x for x in h) for h in (ha_t, hb_t, hp_t, hq_t))
    g1p, g2p = G_single(0, 1, 1, hp_t), G_single(0, 1, 2, hp_t)
    lp = [g1p[i] + g2p[i] - 2 * G_single(0, 1, 1, g2p)[i] for i in range(N)]
    g1q, g2q = G_single(1, 0, 1, hq_t), G_single(1, 0, 2, hq_t)
    lq = [g1q[i] + g2q[i] - 2 * G_single(1, 0, 1, g2q)[i] for i in range(N)]
    m_top = (sum(x * x for x in lp) + sum(x * x for x in lq)) / N_t

    print("256x256 FULL GAME VERIFICATION PASSED:")
    print(f"  ||P01 hp - hp|| = {e01:.3e}, ||P10 hq - hq|| = {e10:.3e}")
    print(f"  r = {r_dir:.12f}, v = {v_dir:.12f}, r+4*gam*v-s2 = {r_dir+4*gam*v_dir-s2:+.12f}")
    print(f"  D_end_pq/n = {d_pq:.12f}, D_end_ab/n = {d_ab:.6e}, balance_err = {abs(bal):.3e}")
    print(f"  W_col = {Wcol:.12f} < w_2 = {w2:.12f}")
    print(f"  W_top = {W_top:.15f} (res={res:.3e}), W_top - w_2 = {W_top - w2:+.12e}, m_top = {m_top:.12f}")


if __name__ == "__main__":
    main()

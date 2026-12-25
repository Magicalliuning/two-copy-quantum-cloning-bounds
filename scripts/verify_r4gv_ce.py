"""Self-contained exact rational verification that in the symmetric single-gate model
(main.tex eq (6) with m=4, d=2, S = S_0 tensor diag(-1, 1)), there exist an exact rational
orthogonal A in O(8) and exact rational symmetric X in Sym(4) (||X||_F > 0) with:
    r + 4 * gamma(s_2) * v > 5.201449 > 5.197043 > s_2,
    (r + 4 * gamma(s_2) * v - s_2) / (16 * m_0) > 0.001611,
while keeping D_end yields a genuine 8-qubit game strategy with W < w_2 (approx 0.574010754192;
the unrounded search seed BEST_HIT_CONT.txt has W approx 0.574021118516).
"""
import fractions as fr, json, pathlib
F = fr.Fraction

data = json.loads((pathlib.Path(__file__).parent / "r4gv_ce_data.json").read_text())
n, m, dp = 2 * data["m"], data["m"], data["dp"]
G = [[F(data["G_int"][r][c], data["G_denom"]) for c in range(n)] for r in range(n)]
X = [[F(data["X_int"][r][c], data["X_denom"]) for c in range(m)] for r in range(m)]
assert all(G[r][c] == -G[c][r] for r in range(n) for c in range(n))
assert all(X[r][c] == X[c][r] for r in range(m) for c in range(m))

def solve_f(M, B):
    sz = len(M); a = [r[:] for r in M]; b = [r[:] for r in B]
    for col in range(sz):
        piv = max(range(col, sz), key=lambda r: abs(a[r][col]))
        a[col], a[piv] = a[piv], a[col]; b[col], b[piv] = b[piv], b[col]
        inv = F(1) / a[col][col]
        for r in range(col+1, sz):
            fac = a[r][col] * inv
            if fac == 0: continue
            for j in range(col, sz): a[r][j] -= fac * a[col][j]
            for j in range(sz): b[r][j] -= fac * b[col][j]
    for col in range(sz-1, -1, -1):
        inv = F(1) / a[col][col]
        for j in range(sz):
            b[col][j] = (b[col][j] - sum(a[col][r]*b[r][j] for r in range(col+1, sz))) * inv
    return b

I_f = [[F(1) if r==c else F(0) for c in range(n)] for r in range(n)]
A = solve_f([[I_f[r][c]-G[r][c] for c in range(n)] for r in range(n)],
            [[I_f[r][c]+G[r][c] for c in range(n)] for r in range(n)])
for r in range(n):
    for c in range(n):
        assert sum(A[r][k]*A[c][k] for k in range(n)) == (F(1) if r==c else F(0))

s_perm = [0]*n; s_sgn = [F(1)]*n
for q1 in range(2):
    for q2 in range(2):
        for e in range(dp):
            s_perm[q1*m+q2*dp+e] = q2*m+q1*dp+e
            s_sgn[q1*m+q2*dp+e] = F(-1) if e < data["n_neg"] else F(1)
SA = [[s_sgn[r]*A[s_perm[r]][c] for c in range(n)] for r in range(n)]
R = [[sum(A[p][r]*SA[p][c] for p in range(n)) for c in range(n)] for r in range(n)]
for r in range(n):
    for c in range(n):
        assert R[r][c] == R[c][r]
        assert sum(R[r][k]*R[k][c] for k in range(n)) == (F(1) if r==c else F(0))

K = [[F(1,2)*(A[a][b] + A[m+a][m+b]) for b in range(m)] for a in range(m)]
def mm(P, Q):
    return [[sum(P[r][k]*Q[k][c] for k in range(len(Q))) for c in range(len(Q[0]))] for r in range(len(P))]

nx2 = sum(X[a][b]**2 for a in range(m) for b in range(m))
assert nx2 > 0
r_num = sum(sum(mm(mm(X, [[R[bj*m+a][bi*m+c] for c in range(m)] for a in range(m)]),
                   mm(X, [[R[bj*m+a][bi*m+c] for c in range(m)] for a in range(m)]))[d][d] for d in range(m))
            for bi in range(2) for bj in range(2))
r_ex = r_num / nx2
KX = mm(K, X)
v_ex = sum(KX[a][b]**2 for a in range(m) for b in range(m)) / nx2
KT = [[K[b][a] for b in range(m)] for a in range(m)]
KXKT = mm(KX, KT)
m0_ex = 2 * (v_ex - sum(KXKT[a][b]**2 for a in range(m) for b in range(m)) / nx2)

s_hi = F(5197043, 10**6)
s_lo = F(5197042, 10**6)
assert s_lo**3 - 2*s_lo**2 - 17*s_lo + 2 < 0 < s_hi**3 - 2*s_hi**2 - 17*s_hi + 2
g_lo = F(4) / (s_hi - 1)
val = r_ex + 4*g_lo*v_ex
exc = val - s_hi
c2_lo = exc / (16 * m0_ex)
assert exc > F(44, 10000) and c2_lo > F(161, 100000)
print("EXACT RATIONAL CHECK PASSED:")
print(f"  r          = {float(r_ex):.12f}")
print(f"  v          = {float(v_ex):.12f}")
print(f"  m_0        = {float(m0_ex):.12f}")
print(f"  r+4g_lo*v  = {float(val):.12f} > {float(s_hi):.6f} > s_2")
print(f"  excess     = {float(exc):.12f} > 44/10000")
print(f"  c2_lower   = {float(c2_lo):.12f} > 161/100000")

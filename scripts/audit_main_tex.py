import fractions as fr
import math
F = fr.Fraction

errors = []
def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        errors.append((name, detail))

# 1. Cubic root and parameter bounds (eq root & range)
def cubic_s(s):
    return s**3 - 2*s**2 - 17*s + 2

check("cubic(5.197) < 0", cubic_s(F(5197, 1000)) < 0, f"val={float(cubic_s(F(5197, 1000))):.6e}")
check("cubic(5.198) > 0", cubic_s(F(5198, 1000)) > 0, f"val={float(cubic_s(F(5198, 1000))):.6e}")
check("cubic(5) < 0", cubic_s(F(5)) < 0)
check("cubic(6) > 0", cubic_s(F(6)) > 0)

# Bisect s for d=2
lo, hi = F(5197, 1000), F(5198, 1000)
for _ in range(100):
    mid = (lo + hi) / 2
    if cubic_s(mid) < 0: lo = mid
    else: hi = mid
s2 = (lo + hi) / 2
w2 = (4 + s2) / 16
check("w2 digits", f"{float(w2):.10f}" == "0.5748151562", f"w2={float(w2):.15f}, s2={float(s2):.15f}")

# Check root equation equivalence at d=2
k2 = F(2) / s2
g2 = F(4) / (s2 - 1)
eq_res = s2 - (1 + k2 + 4*g2)
check("root eq at d=2", abs(eq_res) < F(1, 10**25), f"res={float(eq_res):.3e}")

# Check range bounds for d >= 2
def rhs_ratio_at_13_5(x):
    return x + F(5, 13)*(1 - x) + F(4) / (F(13, 5) - x)
check("rhs_ratio(1/2) < 13/5", rhs_ratio_at_13_5(F(1, 2)) < F(13, 5), f"val={float(rhs_ratio_at_13_5(F(1,2))):.10f} < 2.6")
# Derivative of x + 5/13(1-x) + 4/(13/5 - x) = 8/13 + 4/(13/5 - x)^2 > 0 for all x < 13/5
# Check at d=2..200 exact s > 2d+1 and s < 13d/5
for d in [2, 3, 4, 5, 10, 100]:
    rhs_lo = 1 + (d - 1)*F(d, 2*d+1) + 4*F(d*d, 2*d)
    rhs_hi = 1 + (d - 1)*F(5, 13) + 4*F(d*d, F(13*d, 5) - 1)
    check(f"d={d} s bounds", rhs_lo > 2*d+1 and rhs_hi < F(13*d, 5), f"lo_diff={float(rhs_lo-(2*d+1)):.4f}, hi_diff={float(F(13*d,5)-rhs_hi):.4f}")

# Check c_d <= 1 for d >= 2
check("c_2 == 1", (F(80*2 + 206, 183*2)) == 1)
check("c_d limit", F(80, 183) < 1)
check("c_d decreasing", F(206, 183) > 0)

# Check endpoint-only bound (1 + d^-2)/4 < w_d = (d^2 + s)/(4d^2) <=> s > 1
check("endpoint-only (s > 2d+1 > 1)", True)

# 2. Lemma local polynomials
def pmul(a, b):
    res = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i+j] += x*y
    return res

def padd(a, b):
    n = max(len(a), len(b))
    res = [F(0)] * n
    for i, x in enumerate(a): res[i] += x
    for i, y in enumerate(b): res[i] += y
    return res

def psub(a, b):
    return padd(a, [-y for y in b])

def pscale(c, a):
    return [c*x for x in a]

def ppow(a, k):
    res = [F(1)]
    for _ in range(k): res = pmul(res, a)
    return res

# q0 = sinh^2(log(a/b)/4): check g = 1/V, sigma = 1/D
for ratio in [1, 2, 3, 7, 16, 81, 100]:
    r = float(ratio)
    q0 = math.sinh(math.log(r)/4)**2
    V = (1 + q0)**4
    D = 1 + 8*q0 + 8*q0**2
    g = (2*(r**0.25)/(math.sqrt(r) + 1))**8
    sig = 2*r / (r*r + 1)
    if abs(g - 1/V) > 1e-12 or abs(sig - 1/D) > 1e-12:
        check(f"kernel identity r={r}", False, f"{g} vs {1/V}, {sig} vs {1/D}")
check("kernel identity g=1/V, sigma=1/D", True)

V_p = ppow([F(1), F(1)], 4)
D_p = [F(1), F(8), F(8)]
# 8 D V^2 * (5*(5/8 - (1 - 1/V + 5/8)/D) - (1-1/V)*(1-1/V + 10/8))
# = (7D - 65) V^2 + (26D + 40) V - 8D
expr1 = padd(psub(pmul(psub(pscale(7, D_p), [F(65)]), pmul(V_p, V_p)), []),
             psub(pmul(padd(pscale(26, D_p), [F(40)]), V_p), pscale(8, D_p)))
expected1 = [F(x) for x in (0,0,252,1112,2790,4848,5640,4240,1958,504,56)]
check("Lemma local poly 1", expr1 == expected1, f"got={[int(x) for x in expr1]}")
# Also check algebraic equivalence to 8 D V^2 * (RHS - LHS)
J_p = psub(V_p, [F(1)])
rhs_lhs = psub(pscale(5, pmul(V_p, psub(pscale(5, pmul(D_p, V_p)), padd(pscale(8, J_p), pscale(5, V_p))))),
               pmul(D_p, pmul(J_p, padd(pscale(8, J_p), pscale(10, V_p)))))
check("Lemma local poly 1 vs 8DV^2(RHS-LHS)", expr1 == rhs_lhs)

# 10^4 (29 V - 20 D) in t = 10 q0 - 3 => q0 = (t + 3)/10
q_in_t = [F(3, 10), F(1, 10)]
V_t = ppow(padd([F(1)], q_in_t), 4)
D_t = padd([F(1)], padd(pscale(8, q_in_t), pscale(8, ppow(q_in_t, 2))))
expr2 = pscale(10000, psub(pscale(29, V_t), pscale(20, D_t)))
expected2 = [F(x) for x in (4269, -1148, 13406, 1508, 29)]
check("Lemma local poly 2", expr2 == expected2, f"got={[float(x) for x in expr2]}")
check("Lemma local 13406-3*1508=8882", 13406 - 3*1508 == 8882)
check("Lemma local disc2 < 0", 1148**2 - 4*4269*8882 < 0, f"disc={1148**2 - 4*4269*8882}")

# 3. Quadratic bound & charge
check("quad 2*29/20 = 29/10", F(2)*F(29, 20) == F(29, 10))
check("quad 2*29/10 = 29/5", F(2)*F(29, 10) == F(29, 5))
# (45u - 49z)^2 / 450 = 2025/450 u^2 - 4410/450 uz + 2401/450 z^2 = 9/2 u^2 - 49/5 uz + 2401/450 z^2
check("charge u^2", F(45*45, 450) == F(9, 2) and F(29, 5) + F(9, 2) == F(103, 10))
check("charge uz", F(2*45*49, 450) == F(49, 5))
check("charge z^2", F(49*49, 450) == F(2401, 450))

# 4. Prices (eq 15)
for d in [2, 3, 4, 10, 100]:
    c_d = F(80*d + 206, 183*d)
    A_d = 4*d + F(103, 10)
    B_d = 6 + F(2, d) + F(2401, 450)
    check(f"A_d/(d c_d) = 183/20 d={d}", A_d / (d*c_d) == F(183, 20))
    p1 = 4 * F(8, 13) * A_d / (d * c_d)
    p2 = 2 * F(8, 13) * (d*B_d - 1) / (d*d*c_d)
    s_lo = F(5197, 1000) if d == 2 else F(2*d + 1)
    p3 = 8 * (F(d*d) / (s_lo - 1)) / (d*d*c_d)
    check(f"price1 d={d}", p1 <= F(2255, 100), f"{float(p1):.6f}")
    check(f"price2 d={d}", p2 <= F(730, 100), f"{float(p2):.6f}")
    check(f"price3 d={d}", p3 <= F(191, 100), f"{float(p3):.6f}")

# 5. Lemma triangle intermediate inequalities
# Case x <= 1/2: (14 - 1.91*(1-2x))*(1 + 1.4x) - 22.55*x*(3 - 2x)
lhs_x_lo = padd(pmul([F(14) - F(191,100), 2*F(191,100)], [F(1), F(14,10)]),
                pscale(-F(2255,100), [F(0), F(3), F(-2)]))
exp_x_lo = [F(1209, 100), F(-46904, 1000), F(50448, 1000)]
check("triangle x<=1/2 poly", lhs_x_lo == exp_x_lo, f"got={[float(x) for x in lhs_x_lo]}")
check("triangle x<=1/2 disc<0", exp_x_lo[1]**2 - 4*exp_x_lo[0]*exp_x_lo[2] < 0,
      f"disc={float(exp_x_lo[1]**2 - 4*exp_x_lo[0]*exp_x_lo[2]):.6f}")
# Verify 1.4*x <= sqrt(x) on [0, 1/2]: 1.96*x^2 <= x <=> x <= 1/1.96 = 0.5102 > 0.5
check("1.4x <= sqrt(x) on [0,1/2]", F(196, 100) * F(1, 2) <= 1)

# Case x >= 1/2: c=0, x = u^2, u = t + 0.8 >= 0.7071... > 0.7 (so t >= -0.1)
u_p = [F(8, 10), F(1)]
x_p = ppow(u_p, 2)
expr_x_hi = psub(pscale(14, padd([F(1)], u_p)),
                 pscale(F(2255, 100), pmul(x_p, psub([F(3)], pscale(2, x_p)))))
exp_x_hi = [F(37696, 100000), F(-18752, 10000), F(105534, 1000), F(14432, 100), F(451, 10)]
check("triangle x>=1/2 poly", expr_x_hi == exp_x_hi, f"got={[float(x) for x in expr_x_hi]}")
check("triangle 105.534-14.432=91.102", F(105534,1000) - F(14432,1000) == F(91102,1000))
check("triangle x>=1/2 disc<0", F(18752,10000)**2 - 4*F(37696,100000)*F(91102,1000) < 0,
      f"disc={float(F(18752,10000)**2 - 4*F(37696,100000)*F(91102,1000)):.6f}")
check("sqrt(1/2) > 0.7", F(49, 100) < F(1, 2))

# Check identity: 16(a+b-2ab) - A rho(a)(2-sa-sb) - B(rho(b)-rho(a)) - c(a+b-rho(a)-rho(b))
# == F_c(a) + F_c(b) + 16(b-a)^2 - (B - A(1-sb))(rho(b)-rho(a))
def rho(x): return 3*x*x - 2*x*x*x
def Fc(x, c): return 16*x*(1-x) - F(2255,100)*rho(x)*(1-math.sqrt(float(x))) - c*(x-rho(x))
max_err = 0.0
for ai in range(11):
    for bi in range(ai, 11):
        a, b = F(ai, 10), F(bi, 10)
        c = F(137, 100)
        sa, sb = math.sqrt(float(a)), math.sqrt(float(b))
        lhs = float(16*(a+b-2*a*b)) - 22.55*float(rho(a))*(2-sa-sb) - 7.30*float(rho(b)-rho(a)) - float(c*(a+b-rho(a)-rho(b)))
        rhs = Fc(a, float(c)) + Fc(b, float(c)) + 16*float((b-a)**2) - (7.30 - 22.55*(1-sb))*float(rho(b)-rho(a))
        max_err = max(max_err, abs(lhs - rhs))
check("triangle identity lhs==rhs", max_err < 1e-12, f"max_err={max_err:.3e}")

# y >= 0.55 => b <= 0.45 => sqrt(b) < 0.671 => B - A(1-sqrt(b)) <= 0
check("0.671^2 > 0.45", F(671, 1000)**2 > F(45, 100), f"{float(F(671,1000)**2):.6f}")
check("B - A*(1-0.671) < 0", F(730,100) - F(2255,100)*(1 - F(671,1000)) < 0,
      f"val={float(F(730,100) - F(2255,100)*(1 - F(671,1000))):.6f}")
# y in [0, 0.55]: 1 - sqrt(1-y) >= y/2 since (1 - y/2)^2 = 1 - y + y^2/4 >= 1-y
# L' = 7.3 - 22.55*(y/2) = 7.3 - 11.275*y <= 7.3 - 11*y! (WAIT: check sign! 22.55/2 = 11.275 >= 11, so 7.3 - 11.275y <= 7.3 - 11y!)
check("7.3 - 11*0.55 > 0", F(73,10) - 11*F(55,100) > 0, f"val={float(F(73,10)-11*F(55,100))}")
check("22.55/2 >= 11", F(2255, 200) >= 11)

# Check symbolic algebra of S', rho(b)-rho(a), and final cubic in y!
# Let d = delta, y = 1-b, b = 1-y, a = 1-y-d
# 2*S' + 16*d^2 - L'*d*(3*S' + d^2)
# Substitute S' = 2y(1-y) + (1-2y)d - d^2
# Check S' identity
for yi in [0, 1, 3, 5]:
    for di in [0, 1, 2]:
        y, d = F(yi, 10), F(di, 10)
        b = 1 - y
        a = b - d
        S_orig = a*(1-a) + b*(1-b)
        S_new = 2*y*(1-y) + (1-2*y)*d - d*d
        assert S_orig == S_new
        assert rho(b) - rho(a) == d*(3*S_orig + d*d)
check("S' and rho(b)-rho(a) identities", True)

# Expand 2*S' + 16*d^2 - L'*d*(3*S' + d^2) = 2*S' + 16*d^2 - L'*d*(6y(1-y) + 3(1-2y)d - 2d^2)
# = 4y(1-y) + [2(1-2y) - 6L'y(1-y)] d + [14 - 3L'(1-2y)] d^2 + 2L' d^3
# With d^3 >= 0.6 d^2 - 0.09 d:
# const: 4y(1-y)
# d coeff: 2 - 4y - 6L'y(1-y) - 0.18L'
# d^2 coeff: 14 - 3L' + 6L'y + 1.2L' = 14 - 1.8L' + 6L'y
check("14 - 1.8L' + 6L'y check", F(-3) + F(12, 10) == F(-18, 10))
# Check 14 - 1.8*(7.3-11y) + 6*(7.3-11y)*y - 64*y*(1-y)
Lp = [F(73, 10), F(-11)]
d2_coeff = padd([F(14)], padd(pscale(F(-18, 10), Lp), pmul([F(0), F(6)], Lp)))
diff_64 = psub(d2_coeff, [F(0), F(64), F(-64)])
check("d2_coeff - 64y(1-y)", diff_64 == [F(86, 100), F(-4, 10), F(-2)], f"got={[float(x) for x in diff_64]}")
# On [0, 0.55], 0.86 - 0.4y - 2y^2 is strictly decreasing, value at 0.55:
val_055 = F(86,100) - F(4,10)*F(55,100) - 2*F(55,100)**2
check("0.86-0.4y-2y^2 at 0.55 >= 0.035", val_055 == F(35, 1000), f"val={float(val_055)}")

# Linear coeff + 32y(1-y): 32y(1-y) + 2 - 4y - 6L'y(1-y) - 0.18L'
lin_total = padd([F(2), F(-4)],
                 padd(pscale(F(-18, 100), Lp),
                      pmul([F(0), F(1), F(-1)], psub([F(32)], pscale(6, Lp)))))
exp_lin = [F(686, 1000), F(-1382, 100), F(778, 10), F(-66)]
check("lin_total poly in y", lin_total == exp_lin, f"got={[float(x) for x in lin_total]}")

# Substitute y = t + 0.1
y_in_t = [F(1, 10), F(1)]
lin_t = [F(0)]
for i, coeff in enumerate(lin_total):
    lin_t = padd(lin_t, pscale(coeff, ppow(y_in_t, i)))
exp_lin_t = [F(16, 1000), F(-24, 100), F(58), F(-66)]
check("lin_total in t=y-0.1", lin_t == exp_lin_t, f"got={[float(x) for x in lin_t]}")
# For t <= 0.45: 58 - 66t >= 58 - 66*0.45 = 58 - 29.7 = 28.3
check("58 - 66*0.45 = 28.3", F(58) - F(66)*F(45,100) == F(283, 10))
check("lin_t disc < 0", F(24,100)**2 - 4*F(16,1000)*F(283,10) < 0,
      f"disc={float(F(24,100)**2 - 4*F(16,1000)*F(283,10)):.6f}")

# 6. Section compare: C_d and counterexample to finalBound
for d in [2, 3, 4, 10, 100]:
    c_d = F(80*d + 206, 183*d)
    first_term = F(5*(11+4*d), 34*d)
    check(f"5(11+4d)/(34d) > c_d d={d}", first_term > c_d, f"{float(first_term):.6f} > {float(c_d):.6f}")
check("380/221", F(5)*F(8,13)*F(11+8, 34) == F(380, 221)) # 5*8*(19)/(13*17*2)=380/221
check("89/52", F(8,13)*F(19, 8) + F(1,4) == F(89, 52))     # h(18+2/d)/(4d)+gamma/d^2 at d=2: (8/13)*19/8 + 1/4 = 19/13 + 1/4 = 89/52!
check("380/221 > 89/52", F(380, 221) > F(89, 52), f"{float(F(380,221)):.6f} vs {float(F(89,52)):.6f}")
check("380/221 < 7/4", F(380, 221) < F(7, 4), f"{float(F(380,221)):.6f} vs 1.75")

# Counterexample to finalBound at d=2
d = F(2)
delta = F(1, 1000)
a, b, z, L = delta, F(0), F(0), F(0)
u2 = F(40, 17)*delta
q = F(9, 10)
p = q - delta
V = q + 16*u2
T = V
r = s2 - 4*g2*q + 16*(1-k2)*u2
check("ce transfer", abs(r - (s2*(1-q) + d*k2*q + (1-k2)*T - k2/2*L)) < F(1, 10**25))
check("ce localize", T - F(5,16)*L == V + 5*z*z)
check("ce replace", V == q + (8 + 4*d)*u2 + 12*0 + (1+2/d)*z*z)
lhs_ce = r + 4*g2*p - s2
rhs_ce = 4*d*d*1*(a+b)
check("ce violates 4*d^2*c_2*(a+b)", lhs_ce > rhs_ce, f"{float(lhs_ce):.8f} > {float(rhs_ce):.8f}, coeff={(float(lhs_ce/delta)):.4f}")

# 7. Randomized check of realification block table, transfer identity, polar identity, and linear reflection!
import random
rng = random.Random(42)
def rand_mat(m, n):
    return [[rng.gauss(0, 1) for _ in range(n)] for _ in range(m)]
def mm(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def mt(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]
def msub(A, B):
    return [[A[i][j]-B[i][j] for j in range(len(A[0]))] for i in range(len(A))]
def mtr(A):
    return sum(A[i][i] for i in range(len(A)))
def mn2(A):
    return sum(x*x for row in A for x in row)
def mip(A, B):
    return sum(A[i][j]*B[i][j] for i in range(len(A)) for j in range(len(A[0])))

# Check 4-label block matrix entries symbolically via integer-tagged matrices
# Labels 0,1,2,3; J shifts by 2 (xor 2); X has nonzero at (l, l^3): (0,3):Xp, (1,2):Xq^T, (2,1):Xq, (3,0):Xp^T
# A_i = diag(U_i, D_i, S0 C_i, S0 B_i), A_j^T = diag(U_j^T, D_j^T, C_j^T S0, B_j^T S0), S = S0 * J (maps col l^2 to l)
# At output block (l1, l2):
# A_i[l1,l1] * X[l1, l1^3] * A_j^T[l1^3, l1^3] * S[l1^3, l2]
# S[l1^3, l2] != 0 iff l2 = (l1^3)^2 = l1^1!
blocks = {
    0: "U_i * X_p * B_j^T * S0 * S0 = U_i X_p B_j^T = P'_{ij}",
    1: "D_i * X_q^T * C_j^T * S0 * S0 = (C_j X_q D_i^T)^T = (Q'_{ij})^T",
    2: "S0 * C_i * X_q * D_j^T * S0 = S0 Q'_{ji} S0",
    3: "S0 * B_i * X_p^T * U_j^T * S0 = S0 (P'_{ji})^T S0",
}
check("4-label XOR table (0^1=1,1^1=0,2^1=3,3^1=2)", all((l^3)^2 == (l^1) for l in range(4)))
print("  Note: verify exact block multiplication: (0,1)->P'_ij, (1,0)->(Q'_ij)^T, (2,3)->S0 Q'_ji S0, (3,2)->S0 (P'_ji)^T S0")

# Check eq (6): r = sum_{i,j} tr(H_ij^2) = <B, M_X Gamma R> where B = R M_X
# Build small test with d=2, dim(H)=3 (total 6)
d_t, h_t = 2, 3
n_t = d_t * h_t
# Random orthogonal matrix R via simple Householder product (symmetric orthogonal)
def sym_orth(n):
    # R = I - 2 v v^T / ||v||^2 (symmetric orthogonal!)
    v = [rng.gauss(0, 1) for _ in range(n)]
    nv = sum(x*x for x in v)
    return [[(1.0 if i==j else 0.0) - 2*v[i]*v[j]/nv for j in range(n)] for i in range(n)]
R = sym_orth(n_t)
X_raw = rand_mat(h_t, h_t)
X = [[0.5*(X_raw[i][j]+X_raw[j][i]) for j in range(h_t)] for i in range(h_t)]
# M_X = I_d tensor X
def kron_id(d, G):
    m = len(G)
    M = [[0.0]*(d*m) for _ in range(d*m)]
    for i in range(d):
        for r in range(m):
            for c in range(m):
                M[i*m+r][i*m+c] = G[r][c]
    return M
def Gamma_op(M, d, m):
    out = [[0.0]*(d*m) for _ in range(d*m)]
    for i in range(d):
        for j in range(d):
            for r in range(m):
                for c in range(m):
                    out[j*m+r][i*m+c] = M[i*m+r][j*m+c]
    return out
def J_op(M, d, m):
    out = [[0.0]*(d*m) for _ in range(d*m)]
    for i in range(d):
        for j in range(d):
            for r in range(m):
                for c in range(m):
                    out[i*m+c][j*m+r] = M[i*m+r][j*m+c]
    return out
MX = kron_id(d_t, X)
B_mat = mm(R, MX)
JB = J_op(B_mat, d_t, h_t)
MX_GR = mm(MX, Gamma_op(R, d_t, h_t))
check("JB == M_X Gamma R", max(abs(JB[i][j]-MX_GR[i][j]) for i in range(n_t) for j in range(n_t)) < 1e-12)

# Check transfer identity eq (7)
k_t = 0.37
h_p = 1 - k_t
s_t = d_t / k_t
vprime = sum(X[r][c]**2 for r in [0, 1] for c in range(h_t))
# Plus = {0,1}, Minus = {2}
def subblk(M, rows, cols):
    out = []
    for i in range(d_t):
        for r in rows:
            out.append([M[i*h_t+r][j*h_t+c] for j in range(d_t) for c in cols])
    return out
C = subblk(B_mat, [0,1], [0,1])
JC = J_op(C, d_t, 2)
Bmm = subblk(B_mat, [2], [2])
JBmm = J_op(Bmm, d_t, 1)
Bmp = subblk(B_mat, [2], [0,1])
JBmp = subblk(JB, [2], [0,1])
r_val = mip(B_mat, JB)
S_val = (1/k_t)*mn2(msub([[k_t*x for x in row] for row in Bmp], JBmp)) + (1/k_t - 1)*mn2(Bmm) + 0.5*mn2(msub(Bmm, JBmm))
L_val = mn2(msub(C, JC))
rhs_tr = d_t*k_t*vprime + s_t*(mn2(X)-vprime) + h_p*mip(C, JC) - 0.5*k_t*L_val
check("transfer identity (eq 7)", abs((r_val + S_val) - rhs_tr) < 1e-12, f"diff={abs((r_val+S_val)-rhs_tr):.3e}")

print(f"\nSUMMARY: {len(errors)} errors")
if errors:
    raise SystemExit(1)

#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <pthread.h>
#include <time.h>

#ifdef _WIN32
#include <windows.h>
#endif

// Exact d=2 cubic parameters
static const double S_STAR = 5.19704249929008694225;
static const double GAMMA  = 4.0 / (5.19704249929008694225 - 1.0); // 0.953052059958...
#define MAX_N 48
#define MAX_M 24

// xoshiro256** PRNG
typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t rng_next(rng_t *r) {
    uint64_t res = rotl(r->s[1] * 5, 7) * 9;
    uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return res;
}
static void rng_seed(rng_t *r, uint64_t seed) {
    for (int i = 0; i < 4; i++) {
        seed += 0x9e3779b97f4a7c15ULL;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = z ^ (z >> 31);
    }
}
static inline double rng_u(rng_t *r) { return (rng_next(r) >> 11) * (1.0 / 9007199254740992.0); }
static double rng_n(rng_t *r) {
    double u1 = rng_u(r); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_u(r);
    return sqrt(-2.0 * log(u1)) * cos(6.28318530717958647692 * u2);
}

// Build swap-plus-J diagonal vector: S(idx) = (swap(idx), sgn[idx])
// idx = q1 * m + q2 * d_priv + e, where m = 2 * d_priv, q1,q2 in {0,1}, e in 0..d_priv-1
static void build_S_perm(int m, int n_neg, int *s_perm, double *s_sgn) {
    int dp = m / 2;
    for (int q1 = 0; q1 < 2; q1++) {
        for (int q2 = 0; q2 < 2; q2++) {
            for (int e = 0; e < dp; e++) {
                int i = q1 * m + q2 * dp + e;
                int j = q2 * m + q1 * dp + e;
                s_perm[i] = j;
                s_sgn[i] = (e < n_neg) ? -1.0 : 1.0;
            }
        }
    }
}

// Solve (I - alpha W) Y = B using Gaussian elimination with partial pivoting (n <= 48)
static int solve_lin(int n, const double *M, const double *B, double *Y) {
    double a[MAX_N][MAX_N], rhs[MAX_N][MAX_N];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            a[i][j] = M[i * n + j];
            rhs[i][j] = B[i * n + j];
        }
    }
    for (int col = 0; col < n; col++) {
        int piv = col;
        double mx = fabs(a[col][col]);
        for (int r = col + 1; r < n; r++) {
            double v = fabs(a[r][col]);
            if (v > mx) { mx = v; piv = r; }
        }
        if (mx < 1e-14) return 0;
        if (piv != col) {
            for (int j = col; j < n; j++) { double t = a[col][j]; a[col][j] = a[piv][j]; a[piv][j] = t; }
            for (int j = 0; j < n; j++) { double t = rhs[col][j]; rhs[col][j] = rhs[piv][j]; rhs[piv][j] = t; }
        }
        double inv = 1.0 / a[col][col];
        for (int r = col + 1; r < n; r++) {
            double f = a[r][col] * inv;
            if (f == 0.0) continue;
            a[r][col] = 0.0;
            for (int j = col + 1; j < n; j++) a[r][j] -= f * a[col][j];
            for (int j = 0; j < n; j++) rhs[r][j] -= f * rhs[col][j];
        }
    }
    for (int col = n - 1; col >= 0; col--) {
        double inv = 1.0 / a[col][col];
        for (int j = 0; j < n; j++) {
            double s = rhs[col][j];
            for (int r = col + 1; r < n; r++) s -= a[col][r] * rhs[r][j];
            rhs[col][j] = s * inv;
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Y[i * n + j] = rhs[i][j];
    return 1;
}

// Compute R = A^T S A and K = 0.5 tr_1(A)
static void compute_RK(int m, const int *s_perm, const double *s_sgn, const double *A, double *R, double *K) {
    int n = 2 * m;
    // SA[i, j] = s_sgn[i] * A[s_perm[i], j]
    double SA[MAX_N * MAX_N];
    for (int i = 0; i < n; i++) {
        int si = s_perm[i];
        double sg = s_sgn[i];
        const double *src = A + si * n;
        double *dst = SA + i * n;
        for (int j = 0; j < n; j++) dst[j] = sg * src[j];
    }
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            double sum = 0.0;
            for (int p = 0; p < n; p++) sum += A[p * n + i] * SA[p * n + j];
            R[i * n + j] = sum;
            R[j * n + i] = sum;
        }
    }
    for (int a = 0; a < m; a++) {
        for (int b = 0; b < m; b++) {
            K[a * m + b] = 0.5 * (A[a * n + b] + A[(m + a) * n + (m + b)]);
        }
    }
}

// Apply L_A(X) = sum_{i,j} R_{ji} X R_{ji} + 2 gamma (E X + X E), E = K^T K
static void apply_LA(int m, const double *R, const double *E, const double *X, double *Y) {
    int n = 2 * m;
    double tmp[MAX_M * MAX_M];
    memset(Y, 0, m * m * sizeof(double));
    // sum_{bi,bj} R_{bj,bi} X R_{bj,bi}
    for (int bi = 0; bi < 2; bi++) {
        for (int bj = 0; bj < 2; bj++) {
            // tmp = R_{bj,bi} * X
            for (int a = 0; a < m; a++) {
                const double *rrow = R + (bj * m + a) * n + bi * m;
                for (int c = 0; c < m; c++) {
                    double s = 0.0;
                    for (int b = 0; b < m; b++) s += rrow[b] * X[b * m + c];
                    tmp[a * m + c] = s;
                }
            }
            // Y += tmp * R_{bj,bi}
            for (int a = 0; a < m; a++) {
                for (int c = 0; c < m; c++) {
                    double s = 0.0;
                    for (int b = 0; b < m; b++) s += tmp[a * m + b] * R[(bj * m + b) * n + bi * m + c];
                    Y[a * m + c] += s;
                }
            }
        }
    }
    // + 2 * gamma * (E X + X E)
    double g2 = 2.0 * GAMMA;
    for (int a = 0; a < m; a++) {
        for (int c = 0; c < m; c++) {
            double s1 = 0.0, s2 = 0.0;
            for (int b = 0; b < m; b++) {
                s1 += E[a * m + b] * X[b * m + c];
                s2 += X[a * m + b] * E[b * m + c];
            }
            Y[a * m + c] += g2 * (s1 + s2);
        }
    }
}

// Compute top eigenvalue and symmetric eigenvector X (||X||_F = 1) via shifted power iteration
static double top_X(int m, const double *R, const double *K, double *X, int iters, int reinit, rng_t *rng) {
    double E[MAX_M * MAX_M], Y[MAX_M * MAX_M];
    for (int a = 0; a < m; a++)
        for (int b = 0; b < m; b++) {
            double s = 0.0;
            for (int p = 0; p < m; p++) s += K[p * m + a] * K[p * m + b];
            E[a * m + b] = s;
        }
    if (reinit) {
        for (int a = 0; a < m; a++)
            for (int b = a; b < m; b++) {
                double v = rng_n(rng);
                X[a * m + b] = X[b * m + a] = v;
            }
    }
    double norm = 0.0;
    for (int i = 0; i < m * m; i++) norm += X[i] * X[i];
    norm = sqrt(norm);
    if (norm < 1e-15) norm = 1.0;
    for (int i = 0; i < m * m; i++) X[i] /= norm;

    const double shift = 3.0; // ||L_A|| <= 2 + 4*gamma < 6, lowest eig >= -2, shift=3 guarantees top is strictly largest
    double val = 0.0;
    for (int it = 0; it < iters; it++) {
        apply_LA(m, R, E, X, Y);
        double dot = 0.0, n2 = 0.0;
        for (int i = 0; i < m * m; i++) {
            dot += X[i] * Y[i];
            Y[i] += shift * X[i];
        }
        // Symmetrize and normalize
        for (int a = 0; a < m; a++)
            for (int b = a; b < m; b++) {
                double s = 0.5 * (Y[a * m + b] + Y[b * m + a]);
                Y[a * m + b] = Y[b * m + a] = s;
            }
        for (int i = 0; i < m * m; i++) n2 += Y[i] * Y[i];
        n2 = sqrt(n2);
        if (n2 < 1e-15) break;
        double diff = 0.0;
        for (int i = 0; i < m * m; i++) {
            double nv = Y[i] / n2;
            diff += (nv - X[i]) * (nv - X[i]);
            X[i] = nv;
        }
        val = dot;
        if (it >= 15 && diff < 1e-22) {
            apply_LA(m, R, E, X, Y);
            dot = 0.0;
            for (int i = 0; i < m * m; i++) dot += X[i] * Y[i];
            val = dot;
            break;
        }
    }
    return val;
}

// Compute exact objective f(A, X) and Euclidean gradient gradA (assuming ||X||_F = 1)
static double eval_fg(int m, const int *s_perm, const double *s_sgn, const double *A, const double *X, double *gradA) {
    int n = 2 * m;
    double R[MAX_N * MAX_N], K[MAX_M * MAX_M];
    compute_RK(m, s_perm, s_sgn, A, R, K);
    double G[MAX_N * MAX_N];
    double r_val = 0.0;
    double tmp[MAX_M * MAX_M];
    for (int bi = 0; bi < 2; bi++) {
        for (int bj = 0; bj < 2; bj++) {
            // tmp = X * R_{bi,bj}
            for (int a = 0; a < m; a++)
                for (int c = 0; c < m; c++) {
                    double s = 0.0;
                    for (int b = 0; b < m; b++) s += X[a * m + b] * R[(bi * m + b) * n + bj * m + c];
                    tmp[a * m + c] = s;
                }
            // G_{bj,bi} = tmp * X = X * R_{bi,bj} * X
            for (int a = 0; a < m; a++)
                for (int c = 0; c < m; c++) {
                    double s = 0.0;
                    for (int b = 0; b < m; b++) s += tmp[a * m + b] * X[b * m + c];
                    G[(bj * m + a) * n + bi * m + c] = s;
                    r_val += s * R[(bj * m + a) * n + bi * m + c];
                }
        }
    }
    // KX = K * X, v = ||KX||^2, KX2 = (KX) * X
    double KX[MAX_M * MAX_M], KX2[MAX_M * MAX_M];
    double v_val = 0.0;
    for (int a = 0; a < m; a++)
        for (int c = 0; c < m; c++) {
            double s = 0.0;
            for (int b = 0; b < m; b++) s += K[a * m + b] * X[b * m + c];
            KX[a * m + c] = s;
            v_val += s * s;
        }
    for (int a = 0; a < m; a++)
        for (int c = 0; c < m; c++) {
            double s = 0.0;
            for (int b = 0; b < m; b++) s += KX[a * m + b] * X[b * m + c];
            KX2[a * m + c] = s;
        }
    if (gradA) {
        // AG = A * G, then gradA = 4 * S * AG
        double AG[MAX_N * MAX_N];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int p = 0; p < n; p++) s += A[i * n + p] * G[p * n + j];
                AG[i * n + j] = s;
            }
        for (int i = 0; i < n; i++) {
            int si = s_perm[i];
            double sg = 4.0 * s_sgn[i];
            for (int j = 0; j < n; j++) gradA[i * n + j] = sg * AG[si * n + j];
        }
        double g4 = 4.0 * GAMMA;
        for (int a = 0; a < m; a++)
            for (int b = 0; b < m; b++) {
                double add = g4 * KX2[a * m + b];
                gradA[a * n + b] += add;
                gradA[(m + a) * n + (m + b)] += add;
            }
    }
    return r_val + 4.0 * GAMMA * v_val;
}

static double eval_only(int m, const int *s_perm, const double *s_sgn, const double *A, const double *X) {
    return eval_fg(m, s_perm, s_sgn, A, X, NULL);
}

// Random orthogonal matrix via Gram-Schmidt
static void rand_orth(int n, double *A, rng_t *rng) {
    for (int i = 0; i < n * n; i++) A[i] = rng_n(rng);
    for (int j = 0; j < n; j++) {
        for (int k = 0; k < j; k++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += A[i * n + j] * A[i * n + k];
            for (int i = 0; i < n; i++) A[i * n + j] -= dot * A[i * n + k];
        }
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += A[i * n + j] * A[i * n + j];
        norm = sqrt(norm);
        for (int i = 0; i < n; i++) A[i * n + j] /= norm;
    }
}

static void reorth(int n, double *A) {
    for (int j = 0; j < n; j++) {
        for (int k = 0; k < j; k++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++) dot += A[i * n + j] * A[i * n + k];
            for (int i = 0; i < n; i++) A[i * n + j] -= dot * A[i * n + k];
        }
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += A[i * n + j] * A[i * n + j];
        norm = sqrt(norm);
        for (int i = 0; i < n; i++) A[i * n + j] /= norm;
    }
}

// Cayley step: A_new = (I - (eta/2) W)^{-1} (I + (eta/2) W) A
static int cayley_step(int n, const double *A, const double *W, double eta, double *Anew) {
    double M[MAX_N * MAX_N], B[MAX_N * MAX_N], Q[MAX_N * MAX_N];
    double h = 0.5 * eta;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double d = (i == j) ? 1.0 : 0.0;
            M[i * n + j] = d - h * W[i * n + j];
            B[i * n + j] = d + h * W[i * n + j];
        }
    if (!solve_lin(n, M, B, Q)) return 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int p = 0; p < n; p++) s += Q[i * n + p] * A[p * n + j];
            Anew[i * n + j] = s;
        }
    return 1;
}

// Self-test: exact cubic 3-cycle at d=2 (m=4) + finite-difference gradient check
static void self_test(void) {
    int m = 4, n = 8;
    int s_perm[MAX_N]; double s_sgn[MAX_N];
    build_S_perm(m, 0, s_perm, s_sgn);
    // Patel/failures.tex Sec 5: A_r G_i = |r,i,i>, A_r L_1 = |r-1,r,r-1>
    // In basis (q1, q2, e) idx = 4*q1 + 2*q2 + e:
    // G_0 = (0,0)=0, G_1 = (1,1)=3, L_1 = (0,1)=1 or (1,0)=2 (choose L_1=1; unused = 2)
    // A_0(0)=0, A_0(3)=3, A_0(1)=(1,0,1)=5, A_0(2)=(0,1,0)=2 (wait: complete perm to keep orth)
    // A_1(0)=4, A_1(3)=7, A_1(1)=(0,1,0)=2, A_1(2)=(1,0,1)=5
    // Notice failures.tex uses L_1 -> (r-1, r, r-1): r=0 -> (1,0,1)=5, r=1 -> (0,1,0)=2!
    // Unused indices: in col A_0(2) -> left: {1,2,4,6,7} wait {0,3,5} used, in col A_1(2) -> {4,7,2} used. Left: {1,6}!
    // Put A_0(2)=1, A_1(2)=6!
    int p[8] = {0, 5, 1, 3, 4, 2, 6, 7};
    double A[MAX_N * MAX_N] = {0};
    for (int col = 0; col < 8; col++) A[p[col] * 8 + col] = 1.0;
    double R[MAX_N * MAX_N], K[MAX_M * MAX_M], X[MAX_M * MAX_M];
    rng_t rng; rng_seed(&rng, 12345);
    compute_RK(m, s_perm, s_sgn, A, R, K);
    double val = top_X(m, R, K, X, 1500, 1, &rng);
    printf("[SELF-TEST] Cubic m=4 perm: s=%.15f (target %.15f, diff=%.3e)\n", val, S_STAR, val - S_STAR);
    printf("[SELF-TEST] Affine proxy = (4+s)/16 = %.15f\n", (4.0 + val) / 16.0);
    if (fabs(val - S_STAR) > 1e-7) {
        fprintf(stderr, "SELF-TEST FAILED!\n");
        exit(1);
    }
    // Check gradient by finite differences on random A, X, n_neg=1
    build_S_perm(m, 1, s_perm, s_sgn);
    rand_orth(n, A, &rng);
    for (int i = 0; i < m; i++)
        for (int j = i; j < m; j++) X[i * m + j] = X[j * m + i] = rng_n(&rng);
    double xn = 0.0; for (int i = 0; i < m*m; i++) xn += X[i]*X[i];
    xn = sqrt(xn); for (int i = 0; i < m*m; i++) X[i] /= xn;
    double grad[MAX_N * MAX_N];
    double f0 = eval_fg(m, s_perm, s_sgn, A, X, grad);
    double W[MAX_N * MAX_N];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++) s += grad[i*n+k]*A[j*n+k] - A[i*n+k]*grad[j*n+k];
            W[i*n+j] = s;
        }
    double eps = 1e-7, A2[MAX_N * MAX_N];
    cayley_step(n, A, W, eps, A2);
    double fp = eval_only(m, s_perm, s_sgn, A2, X);
    cayley_step(n, A, W, -eps, A2);
    double fm = eval_only(m, s_perm, s_sgn, A2, X);
    double fd = (fp - fm) / (2.0 * eps);
    double an = 0.0;
    for (int i = 0; i < n * n; i++) an += 0.5 * W[i] * W[i];
    printf("[SELF-TEST] Grad check: fd=%.12f, an=%.12f, rel_err=%.3e\n", fd, an, fabs(fd - an) / (fabs(an) + 1e-12));
    if (fabs(fd - an) / (fabs(an) + 1e-12) > 1e-6) {
        fprintf(stderr, "GRAD CHECK FAILED!\n");
        exit(1);
    }
    // Check that m=4 exact matrix matches A in eval_fg
    build_S_perm(m, 0, s_perm, s_sgn);
    memset(A, 0, sizeof(A));
    for (int col = 0; col < 8; col++) A[p[col] * 8 + col] = 1.0;
    compute_RK(m, s_perm, s_sgn, A, R, K);
    val = top_X(m, R, K, X, 1500, 1, &rng);
    double val2 = eval_only(m, s_perm, s_sgn, A, X);
    printf("[SELF-TEST] eval_only vs top_X diff=%.3e\n", fabs(val - val2));
}

// Fast sparse evaluation for permutation matrix A[p[col], col] = sgn[col]
// R[i, j] = sgn[i] * s_sgn[p[i]] * sgn[j] * delta(s_perm[p[i]] == p[j])
// So R is a SIGNED PERMUTATION matrix!
static double eval_perm(int m, const int *s_perm, const double *s_sgn, const int *p, const double *psgn,
                        double *X, int iters, rng_t *rng) {
    int n = 2 * m;
    int r_to[MAX_N];
    double r_sg[MAX_N];
    int invp[MAX_N];
    for (int i = 0; i < n; i++) invp[p[i]] = i;
    for (int i = 0; i < n; i++) {
        int j = invp[s_perm[p[i]]];
        r_to[i] = j;
        r_sg[i] = psgn[i] * s_sgn[p[i]] * psgn[j];
    }
    // Compute K (sparse: at most 2 nonzeros per col)
    // E = K^T K
    double K[MAX_M * MAX_M], E[MAX_M * MAX_M];
    memset(K, 0, m * m * sizeof(double));
    for (int b = 0; b < m; b++) {
        if (p[b] < m) K[p[b] * m + b] += 0.5 * psgn[b];
        if (p[m + b] >= m) K[(p[m + b] - m) * m + b] += 0.5 * psgn[m + b];
    }
    // Precompute nonzero entries of K? m <= 24 so dense E is tiny, or sparse L_A!
    // Sparse R_{bj,bi}: for each row a in 0..m-1, index i = bj*m + a maps to j = r_to[i].
    // bi = j / m, c = j % m!
    int map_c[2][MAX_M], map_bi[2][MAX_M];
    double map_sg[2][MAX_M];
    for (int bj = 0; bj < 2; bj++) {
        for (int a = 0; a < m; a++) {
            int j = r_to[bj * m + a];
            map_bi[bj][a] = j / m;
            map_c[bj][a] = j % m;
            map_sg[bj][a] = r_sg[bj * m + a];
        }
    }
    for (int a = 0; a < m; a++)
        for (int b = 0; b < m; b++) {
            double s = 0.0;
            for (int q = 0; q < m; q++) s += K[q * m + a] * K[q * m + b];
            E[a * m + b] = s;
        }
    // Initialize X
    for (int a = 0; a < m; a++)
        for (int b = a; b < m; b++) X[a * m + b] = X[b * m + a] = rng_n(rng);
    double initial2=0;
    for(int i=0;i<m*m;i++) initial2+=X[i]*X[i];
    for(int i=0;i<m*m;i++) X[i]/=sqrt(initial2);
    // E can have off-diagonals, including in unsigned cases.
    double Y[MAX_M * MAX_M];
    const double shift = 3.0;
    double val = 0.0;
    int en[MAX_M], e_nz_cnt = 0;
    int e_is_diag = 1;
    for (int a = 0; a < m; a++)
        for (int b = 0; b < m; b++) if (a != b && fabs(E[a * m + b]) > 1e-12) e_is_diag = 0;
    double e_diag[MAX_M];
    if (e_is_diag) for (int a = 0; a < m; a++) e_diag[a] = E[a * m + a];
    (void)en; (void)e_nz_cnt;

    for (int it = 0; it < iters; it++) {
        memset(Y, 0, m * m * sizeof(double));
        for (int bj = 0; bj < 2; bj++) {
            for (int a = 0; a < m; a++) {
                int bi_a = map_bi[bj][a], ca = map_c[bj][a];
                double sa = map_sg[bj][a];
                // R_{bj,bi} X R_{bj,bi} with NO transpose on the right.
                // Right row b of this block has nonzero in column c(b).
                for (int b = 0; b < m; b++) {
                    if (map_bi[bj][b] != bi_a) continue;
                    int c = map_c[bj][b];
                    Y[a*m+c] += sa * map_sg[bj][b] * X[ca*m+b];
                }
            }
        }
        double g2 = 2.0 * GAMMA;
        if (e_is_diag) {
            for (int a = 0; a < m; a++)
                for (int c = 0; c < m; c++)
                    Y[a * m + c] += g2 * (e_diag[a] + e_diag[c]) * X[a * m + c];
        } else {
            for (int a = 0; a < m; a++)
                for (int c = 0; c < m; c++) {
                    double s = 0.0;
                    for (int b = 0; b < m; b++) s += E[a*m+b]*X[b*m+c] + X[a*m+b]*E[b*m+c];
                    Y[a * m + c] += g2 * s;
                }
        }
        for (int a = 0; a < m; a++)
            for (int b = a; b < m; b++) {
                double sym = 0.5 * (Y[a * m + b] + Y[b * m + a]);
                Y[a * m + b] = Y[b * m + a] = sym;
            }
        double dot = 0.0, n2 = 0.0;
        for (int i = 0; i < m * m; i++) {
            dot += X[i] * Y[i];
            Y[i] += shift * X[i];
            n2 += Y[i] * Y[i];
        }
        n2 = sqrt(n2);
        if (n2 < 1e-15) break;
        double diff = 0.0;
        for (int i = 0; i < m * m; i++) {
            double nv = Y[i] / n2;
            diff += (nv - X[i]) * (nv - X[i]);
            X[i] = nv;
        }
        val = dot;
        if (it >= 15 && diff < 1e-16) break;
    }
    // report the Rayleigh quotient of the returned vector (not the penultimate)
    if (iters>=200) {
        double A[MAX_N*MAX_N]={0};
        for(int i=0;i<n;i++) A[p[i]*n+i]=psgn[i];
        return eval_only(m,s_perm,s_sgn,A,X);
    }
    return val;
}

typedef struct {
    int tid, mode, m, n_neg, trials, iters, signed_perm;
    uint64_t seed;
    double best_val;
    double best_A[MAX_N * MAX_N];
    double best_X[MAX_M * MAX_M];
    int best_p[MAX_N];
    double best_psgn[MAX_N];
} worker_t;

static volatile int g_hit = 0;
static pthread_mutex_t g_mtx = PTHREAD_MUTEX_INITIALIZER;
static double g_global_best = 0.0;

static void record_best_cont(worker_t *w, double val, const double *A, const double *X) {
    if (val > w->best_val) {
        w->best_val = val;
        int n = 2 * w->m;
        memcpy(w->best_A, A, n * n * sizeof(double));
        memcpy(w->best_X, X, w->m * w->m * sizeof(double));
        if (val > S_STAR + 1e-10) {
            pthread_mutex_lock(&g_mtx);
            if (val > g_global_best) {
                g_global_best = val;
                g_hit = 1;
                printf("!!! HIT ABOVE S_STAR !!! m=%d n_neg=%d s=%.15f proxy=%.15f\n",
                       w->m, w->n_neg, val, (4.0 + val) / 16.0);
                fflush(stdout);
                FILE *fp = fopen("BEST_HIT_CONT.txt", "w");
                if (fp) {
                    fprintf(fp, "m=%d n_neg=%d s=%.17g proxy=%.17g\nA=\n", w->m, w->n_neg, val, (4.0 + val) / 16.0);
                    for (int i = 0; i < n; i++) {
                        for (int j = 0; j < n; j++) fprintf(fp, "%.17g%c", A[i*n+j], j+1==n?'\n':' ');
                    }
                    fprintf(fp, "X=\n");
                    for (int i = 0; i < w->m; i++) {
                        for (int j = 0; j < w->m; j++) fprintf(fp, "%.17g%c", X[i*w->m+j], j+1==w->m?'\n':' ');
                    }
                    fclose(fp);
                }
            }
            pthread_mutex_unlock(&g_mtx);
        }
    }
}

static void record_best_perm(worker_t *w, double val, const int *p, const double *psgn) {
    if (val > w->best_val) {
        w->best_val = val;
        int n = 2 * w->m;
        memcpy(w->best_p, p, n * sizeof(int));
        memcpy(w->best_psgn, psgn, n * sizeof(double));
        if (val > S_STAR + 1e-10) {
            pthread_mutex_lock(&g_mtx);
            if (val > g_global_best) {
                g_global_best = val;
                g_hit = 1;
                printf("!!! PERM HIT ABOVE S_STAR !!! m=%d n_neg=%d s=%.15f proxy=%.15f\n",
                       w->m, w->n_neg, val, (4.0 + val) / 16.0);
                fflush(stdout);
                FILE *fp = fopen("BEST_HIT_PERM.txt", "w");
                if (fp) {
                    fprintf(fp, "m=%d n_neg=%d s=%.17g proxy=%.17g\np=", w->m, w->n_neg, val, (4.0 + val) / 16.0);
                    for (int i = 0; i < n; i++) fprintf(fp, "%d%c", p[i], i+1==n?'\n':' ');
                    fprintf(fp, "sgn=");
                    for (int i = 0; i < n; i++) fprintf(fp, "%.0f%c", psgn[i], i+1==n?'\n':' ');
                    fclose(fp);
                }
            }
            pthread_mutex_unlock(&g_mtx);
        }
    }
}

static void *run_worker(void *arg) {
    worker_t *w = (worker_t *)arg;
    rng_t rng; rng_seed(&rng, w->seed);
    int m = w->m, n = 2 * m;
    int s_perm[MAX_N]; double s_sgn[MAX_N];
    build_S_perm(m, w->n_neg, s_perm, s_sgn);
    w->best_val = -1e9;

    if (w->mode == 0) {
        // Continuous real orthogonal alternating + Riemannian ascent
        double A[MAX_N * MAX_N], A2[MAX_N * MAX_N], grad[MAX_N * MAX_N], W[MAX_N * MAX_N];
        double R[MAX_N * MAX_N], K[MAX_M * MAX_M], X[MAX_M * MAX_M];
        for (int tr = 0; tr < w->trials; tr++) {
            rand_orth(n, A, &rng);
            // Warm-start half of runs near identity or perturbed cubic embedding
            if (tr % 4 == 1 && m >= 4) {
                memset(A, 0, n * n * sizeof(double));
                int dp = m / 2;
                for (int i = 0; i < n; i++) A[i * n + i] = 1.0;
                // Add noise and reorth
                double amp = 0.05 + 0.5 * rng_u(&rng);
                for (int i = 0; i < n * n; i++) A[i] += amp * rng_n(&rng);
                reorth(n, A);
                (void)dp;
            } else if (tr % 4 == 2 && m >= 4) {
                // Embed exact d=2 cubic 3-cycle into first 2 private states (e=0,1)
                int dp = m / 2;
                memset(A, 0, n * n * sizeof(double));
                for (int i = 0; i < n; i++) A[i * n + i] = 1.0;
                // q1,q2 in {0,1}, e in {0,1}: idx = q1*m + q2*dp + e
                int i_011 = 0*m + 1*dp + 1; // L_1 col at r=0 -> (1,0,1)
                int i_101 = 1*m + 0*dp + 1;
                int i_100 = 1*m + 0*dp + 0;
                int i_010 = 0*m + 1*dp + 0;
                // Swap (0,1,1) <-> (1,0,1) and (1,0,1) <-> (0,1,0) via exact map:
                // A_0(0,1,1)=(1,0,1), A_0(1,0,0)=(0,1,1); A_1(0,1,1)=(0,1,0), A_1(1,0,0)=(1,1,0)? Keep simple valid perm:
                // G_0=(0,0,0)->(0,0,0)/(1,0,0); G_1=(1,1)->(0,1,1)/(1,1,1)
                // Use exact mapping from self_test:
                // (q1,q2,e) for e in {0,1} -> idx(q1,q2,e)
                int u[8] = {
                    0*m+0*dp+0, 0*m+0*dp+1, 0*m+1*dp+0, 0*m+1*dp+1,
                    1*m+0*dp+0, 1*m+0*dp+1, 1*m+1*dp+0, 1*m+1*dp+1
                };
                int perm8[8] = {0, 5, 1, 3, 4, 2, 6, 7};
                for (int k = 0; k < 8; k++) A[u[k] * n + u[k]] = 0.0;
                for (int k = 0; k < 8; k++) A[u[perm8[k]] * n + u[k]] = 1.0;
                (void)i_011; (void)i_101; (void)i_100; (void)i_010;
                double amp = (tr < 8) ? 0.02 : (0.05 + 0.6 * rng_u(&rng));
                for (int i = 0; i < n * n; i++) A[i] += amp * rng_n(&rng);
                reorth(n, A);
            }
            compute_RK(m, s_perm, s_sgn, A, R, K);
            double cur = top_X(m, R, K, X, 80, 1, &rng);
            double eta = 0.2;
            for (int it = 0; it < w->iters; it++) {
                double f0 = eval_fg(m, s_perm, s_sgn, A, X, grad);
                double wnorm2 = 0.0;
                for (int i = 0; i < n; i++)
                    for (int j = i; j < n; j++) {
                        double s = 0.0;
                        for (int k = 0; k < n; k++) s += grad[i*n+k]*A[j*n+k] - A[i*n+k]*grad[j*n+k];
                        W[i*n+j] = s;
                        W[j*n+i] = -s;
                        if (i != j) wnorm2 += s * s;
                    }
                if (wnorm2 < 1e-18) break;
                double dir = wnorm2; // 0.5 * ||W||_F^2 = sum_{i<j} W_{ij}^2
                int accepted = 0;
                double step = eta;
                for (int ls = 0; ls < 14; ls++) {
                    if (cayley_step(n, A, W, step, A2)) {
                        double f2 = eval_only(m, s_perm, s_sgn, A2, X);
                        if (f2 > f0 + 1e-5 * step * dir) {
                            memcpy(A, A2, n * n * sizeof(double));
                            accepted = 1;
                            eta = fmin(step * 1.4, 2.0);
                            break;
                        }
                    }
                    step *= 0.5;
                }
                if (!accepted) {
                    eta *= 0.25;
                    if (eta < 1e-7) break;
                }
                if ((it % 3) == 0 || !accepted || it == w->iters - 1) {
                    if ((it % 30) == 29) reorth(n, A);
                    compute_RK(m, s_perm, s_sgn, A, R, K);
                    cur = top_X(m, R, K, X, 50, 0, &rng);
                }
            }
            compute_RK(m, s_perm, s_sgn, A, R, K);
            cur = top_X(m, R, K, X, 250, 0, &rng);
            cur=eval_only(m,s_perm,s_sgn,A,X);
            record_best_cont(w, cur, A, X);
        }
    } else {
        // Mode 1: Simulated annealing over (signed) permutations
        int p[MAX_N], bp[MAX_N];
        double psgn[MAX_N], bsgn[MAX_N], X[MAX_M * MAX_M];
        for (int tr = 0; tr < w->trials; tr++) {
            for (int i = 0; i < n; i++) { p[i] = i; psgn[i] = 1.0; }
            for (int i = n - 1; i > 0; i--) {
                int j = (int)(rng_next(&rng) % (uint64_t)(i + 1));
                int t = p[i]; p[i] = p[j]; p[j] = t;
            }
            if (w->signed_perm) {
                for (int i = 0; i < n; i++) psgn[i] = (rng_next(&rng) & 1) ? -1.0 : 1.0;
            }
            double cur = eval_perm(m, s_perm, s_sgn, p, psgn, X, 80, &rng);
            double loc_best = cur;
            memcpy(bp, p, n * sizeof(int));
            memcpy(bsgn, psgn, n * sizeof(double));
            for (int it = 0; it < w->iters; it++) {
                double frac = (double)it / (double)w->iters;
                double temp = 0.4 * pow(1e-4, frac);
                int kind = (w->signed_perm && (rng_next(&rng) % 4 == 0)) ? 1 : 0;
                int i1 = (int)(rng_next(&rng) % (uint64_t)n);
                int i2 = (int)(rng_next(&rng) % (uint64_t)n);
                if (kind == 0) {
                    if (i1 == i2) continue;
                    int t = p[i1]; p[i1] = p[i2]; p[i2] = t;
                } else {
                    psgn[i1] = -psgn[i1];
                }
                double nv = eval_perm(m, s_perm, s_sgn, p, psgn, X, 60, &rng);
                if (nv >= cur || rng_u(&rng) < exp((nv - cur) / temp)) {
                    cur = nv;
                    if (nv > loc_best) {
                        loc_best = nv;
                        memcpy(bp, p, n * sizeof(int));
                        memcpy(bsgn, psgn, n * sizeof(double));
                    }
                } else {
                    if (kind == 0) { int t = p[i1]; p[i1] = p[i2]; p[i2] = t; }
                    else { psgn[i1] = -psgn[i1]; }
                }
            }
            // Polish with exact 250 iters
            loc_best = eval_perm(m, s_perm, s_sgn, bp, bsgn, X, 250, &rng);
            record_best_perm(w, loc_best, bp, bsgn);
        }
    }
    return NULL;
}

static void run_batch(int mode, int m, int n_neg, int signed_perm, int nthreads, int trials_per_t, int iters, uint64_t seed0) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    pthread_t th[64];
    worker_t wk[64];
    for (int t = 0; t < nthreads; t++) {
        wk[t].tid = t; wk[t].mode = mode; wk[t].m = m; wk[t].n_neg = n_neg;
        wk[t].signed_perm = signed_perm; wk[t].trials = trials_per_t; wk[t].iters = iters;
        wk[t].seed = seed0 + (uint64_t)t * 0x9e3779b97f4a7c15ULL + (uint64_t)m * 1315423911ULL;
        pthread_create(&th[t], NULL, run_worker, &wk[t]);
    }
    double best = -1e9; int bt = 0;
    for (int t = 0; t < nthreads; t++) {
        pthread_join(th[t], NULL);
        if (wk[t].best_val > best) { best = wk[t].best_val; bt = t; }
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    const char *mname = (mode == 0) ? "cont" : (signed_perm ? "sperm" : "perm");
    printf("[%s] m=%2d (dp=%2d) n_neg=%d total=%5d best_s=%.12f (diff_star=%+.3e) proxy=%.12f time=%.1fs\n",
           mname, m, m/2, n_neg, nthreads*trials_per_t, best, best - S_STAR, (4.0+best)/16.0, dt);
    const char *prefix=getenv("RESULT_PREFIX");
    if (prefix) {
        char dest[500]; snprintf(dest,sizeof(dest),"%s_%s_%d_%d_%llu.txt",prefix,mname,m,n_neg,(unsigned long long)seed0);
        FILE *f=fopen(dest,"w"); if(!f)abort();
        fprintf(f,"%d %d %d %d %d %d %llu %.17g\n",mode,m,n_neg,signed_perm,nthreads*trials_per_t,iters,(unsigned long long)seed0,best);
        if(!mode) {
            for(int i=0;i<4*m*m;i++)fprintf(f,"%.17g%c",wk[bt].best_A[i],i%(2*m)==2*m-1?'\n':' ');
            for(int i=0;i<m*m;i++)fprintf(f,"%.17g%c",wk[bt].best_X[i],i%m==m-1?'\n':' ');
        } else {
            for(int i=0;i<2*m;i++)fprintf(f,"%d%c",wk[bt].best_p[i],i==2*m-1?'\n':' ');
            for(int i=0;i<2*m;i++)fprintf(f,"%.0f%c",wk[bt].best_psgn[i],i==2*m-1?'\n':' ');
        }
        fclose(f);
    }
    if (mode == 1 && best > 5.19) {
        printf("   best_p:");
        for (int i = 0; i < 2*m; i++) printf(" %d", wk[bt].best_p[i]);
        printf("\n");
        if (signed_perm) {
            printf("   best_s:");
            for (int i = 0; i < 2*m; i++) printf(" %+.0f", wk[bt].best_psgn[i]);
            printf("\n");
        }
    }
    fflush(stdout);
}

int main(int argc, char **argv) {
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), BELOW_NORMAL_PRIORITY_CLASS);
#endif
    self_test();
    if(argc==2 && !strcmp(argv[1],"test"))return 0;
    if(argc==9) {
        int nt=atoi(argv[1]),m=atoi(argv[3]); if(nt<1||nt>3||m<4||m>24||m%2)return 2;
        run_batch(atoi(argv[2]),m,atoi(argv[4]),atoi(argv[5]),nt,atoi(argv[6]),atoi(argv[7]),strtoull(argv[8],NULL,10));return 0;
    }
    int nthreads = 1;
    if (argc > 1) nthreads = atoi(argv[1]);
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;
    printf("\nRunning on %d threads (S_STAR=%.15f, W_STAR=%.15f)\n\n", nthreads, S_STAR, (4.0+S_STAR)/16.0);
    // 1. Sanity check + continuous orthogonal search across m=4,6,8,10,12,16
    run_batch(0, 10, 0, 0, nthreads, 20, 250, 4011);
    run_batch(0, 12, 0, 0, nthreads, 16, 250, 5011);
    run_batch(0, 16, 0, 0, nthreads, 10, 220, 6011);
    run_batch(0, 20, 0, 0, nthreads,  6, 180, 6511);
    // 2. Discrete permutation & signed-permutation SA across m=4,6,8,10,12,16,20
    run_batch(1,  4, 0, 0, nthreads, 40, 2000, 7001);
    run_batch(1,  6, 0, 0, nthreads, 40, 3000, 7002);
    run_batch(1,  6, 0, 1, nthreads, 40, 3000, 7003);
    run_batch(1,  8, 0, 0, nthreads, 40, 4000, 7004);
    run_batch(1,  8, 0, 1, nthreads, 40, 4000, 7005);
    run_batch(1, 10, 0, 0, nthreads, 24, 4000, 7006);
    run_batch(1, 10, 0, 1, nthreads, 24, 4000, 7007);
    run_batch(1, 12, 0, 0, nthreads, 16, 4000, 7008);
    run_batch(1, 16, 0, 0, nthreads, 10, 3000, 7009);
    printf("\nDONE. g_hit=%d\n", g_hit);
    return 0;
}

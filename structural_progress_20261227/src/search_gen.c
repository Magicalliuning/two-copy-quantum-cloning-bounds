// Completely unrestricted complex 4-unitary two-copy quantum cloning optimizer
// U_p, U_q in U(4*dA), V_p, V_q in U(4*dB); X_p, X_q in C^{2dA x 2dB}
// Maximizes r + 4*gamma*v where s = 5.19704249929008694225, gamma = 4/(s-1).
// A mixed excess is only a candidate. The endpoint loss still needs to be checked.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <complex.h>
#include <pthread.h>
#include <time.h>
#ifdef _WIN32
#include <windows.h>
#endif

typedef double _Complex cpx;

static const double S_STAR = 5.19704249929008694225;
static const double GAMMA  = 4.0 / (5.19704249929008694225 - 1.0);

#define MAX_D 5
#define MAX_H (2 * MAX_D)
#define MAX_N (4 * MAX_D)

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

// Physical basis index for Alice/Bob: (q1, q2, e) => q1*(2*d) + q2*d + e
// For p (bit 0 = first qubit, bit 1 = second qubit):
//   Alice tests q1=i, free=(q2, e) => row = i*h + f
//   Bob   tests q2=j, free=(q1, e) => row = q1*h + j*d + e
// For q (bit 0 = second qubit, bit 1 = first qubit):
//   Alice tests q2=j, free=(q1, e) => row = q1*h + j*d + e
//   Bob   tests q1=i, free=(q2, e) => row = i*h + f
static inline int tested_row_q1(int d, int i, int f) { return i * (2 * d) + f; }
static inline int tested_row_q2(int d, int j, int f) {
    int q1 = f / d, e = f % d;
    return q1 * (2 * d) + j * d + e;
}

// Compute K_p^A, K_q^A (h x h) or K_p^B, K_q^B
static void compute_K(int d, const cpx *U, int is_q2, cpx *K) {
    int h = 2 * d, n = 4 * d;
    for (int f1 = 0; f1 < h; f1++) {
        for (int f2 = 0; f2 < h; f2++) {
            cpx s = 0.0;
            for (int i = 0; i < 2; i++) {
                int r = is_q2 ? tested_row_q2(d, i, f1) : tested_row_q1(d, i, f1);
                s += U[r * n + (i * h + f2)];
            }
            K[f1 * h + f2] = 0.5 * s;
        }
    }
}

static void compute_E(int h, const cpx *K, cpx *E) {
    for (int a = 0; a < h; a++)
        for (int b = 0; b < h; b++) {
            cpx s = 0.0;
            for (int p = 0; p < h; p++) s += conj(K[p * h + a]) * K[p * h + b];
            E[a * h + b] = s;
        }
}

// Solve complex linear system M Y = B (n x n)
static int c_solve_lin(int n, const cpx *M, const cpx *B, cpx *Y) {
    cpx a[MAX_N][MAX_N], rhs[MAX_N][MAX_N];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            a[i][j] = M[i * n + j];
            rhs[i][j] = B[i * n + j];
        }
    for (int col = 0; col < n; col++) {
        int piv = col;
        double mx = cabs(a[col][col]);
        for (int r = col + 1; r < n; r++) {
            double v = cabs(a[r][col]);
            if (v > mx) { mx = v; piv = r; }
        }
        if (mx < 1e-14) return 0;
        if (piv != col) {
            for (int j = col; j < n; j++) { cpx t = a[col][j]; a[col][j] = a[piv][j]; a[piv][j] = t; }
            for (int j = 0; j < n; j++) { cpx t = rhs[col][j]; rhs[col][j] = rhs[piv][j]; rhs[piv][j] = t; }
        }
        cpx inv = 1.0 / a[col][col];
        for (int r = col + 1; r < n; r++) {
            cpx f = a[r][col] * inv;
            if (f == 0.0) continue;
            a[r][col] = 0.0;
            for (int j = col + 1; j < n; j++) a[r][j] -= f * a[col][j];
            for (int j = 0; j < n; j++) rhs[r][j] -= f * rhs[col][j];
        }
    }
    for (int col = n - 1; col >= 0; col--) {
        cpx inv = 1.0 / a[col][col];
        for (int j = 0; j < n; j++) {
            cpx s = rhs[col][j];
            for (int r = col + 1; r < n; r++) s -= a[col][r] * rhs[r][j];
            rhs[col][j] = s * inv;
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Y[i * n + j] = rhs[i][j];
    return 1;
}

static void rand_unitary(int n, int is_complex, cpx *U, rng_t *rng) {
    for (int i = 0; i < n * n; i++)
        U[i] = is_complex ? (rng_n(rng) + I * rng_n(rng)) : rng_n(rng);
    for (int j = 0; j < n; j++) {
        for (int k = 0; k < j; k++) {
            cpx dot = 0.0;
            for (int i = 0; i < n; i++) dot += conj(U[i * n + k]) * U[i * n + j];
            for (int i = 0; i < n; i++) U[i * n + j] -= dot * U[i * n + k];
        }
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += creal(U[i * n + j])*creal(U[i * n + j]) + cimag(U[i * n + j])*cimag(U[i * n + j]);
        norm = sqrt(norm);
        for (int i = 0; i < n; i++) U[i * n + j] /= norm;
    }
}

static void reunit(int n, int is_complex, cpx *U) {
    for (int j = 0; j < n; j++) {
        if (!is_complex) {
            for (int i = 0; i < n; i++) U[i * n + j] = creal(U[i * n + j]);
        }
        for (int k = 0; k < j; k++) {
            cpx dot = 0.0;
            for (int i = 0; i < n; i++) dot += conj(U[i * n + k]) * U[i * n + j];
            for (int i = 0; i < n; i++) U[i * n + j] -= dot * U[i * n + k];
        }
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += creal(U[i * n + j])*creal(U[i * n + j]) + cimag(U[i * n + j])*cimag(U[i * n + j]);
        norm = sqrt(norm);
        for (int i = 0; i < n; i++) U[i * n + j] /= norm;
    }
}

// Compute U^dag V blocks and exact top (X_p, X_q) with ||X_p||^2 + ||X_q||^2 = 2
// Uses: Y_p = sum_{i,j} (U_{p,i}^dag U_{q,j}) X_q (V_{p,j}^dag V_{q,i})^T + 2 gamma (E_p^A X_p + X_p (E_p^B)^T)
//       Y_q = sum_{i,j} (U_{q,j}^dag U_{p,i}) X_p (V_{q,i}^dag V_{p,j})^T + 2 gamma (E_q^A X_q + X_q (E_q^B)^T)
// Note: eig = (<X_p, Y_p> + <X_q, Y_q>) / (||X_p||^2 + ||X_q||^2) = r + 4*gamma*v.
static double top_XpXq(int dA, int dB,
                       const cpx *Up, const cpx *Uq, const cpx *Vp, const cpx *Vq,
                       cpx *Xp, cpx *Xq, int iters, int reinit, int is_complex, rng_t *rng) {
    int hA = 2 * dA, nA = 4 * dA, hB = 2 * dB, nB = 4 * dB;
    cpx KpA[MAX_H*MAX_H], KqA[MAX_H*MAX_H], KpB[MAX_H*MAX_H], KqB[MAX_H*MAX_H];
    cpx EpA[MAX_H*MAX_H], EqA[MAX_H*MAX_H], EpB[MAX_H*MAX_H], EqB[MAX_H*MAX_H];
    compute_K(dA, Up, 0, KpA); compute_K(dA, Uq, 1, KqA);
    compute_K(dB, Vp, 1, KpB); compute_K(dB, Vq, 0, KqB);
    compute_E(hA, KpA, EpA); compute_E(hA, KqA, EqA);
    compute_E(hB, KpB, EpB); compute_E(hB, KqB, EqB);

    // Precompute M_A[i][j] = Up_i^dag Uq_j (hA x hA), M_B[i][j] = (Vp_j^dag Vq_i) (hB x hB)
    // Wait: (Vp_j^dag Vq_i)_{b, b'} = sum_r conj(Vp[r, j*hB+b]) Vq[r, i*hB+b']
    // Do not conjugate this contraction again.
    cpx MA[2][2][MAX_H*MAX_H], MBc[2][2][MAX_H*MAX_H];
    for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
        for (int a = 0; a < hA; a++) for (int c = 0; c < hA; c++) {
            cpx s = 0.0;
            for (int r = 0; r < nA; r++) s += conj(Up[r * nA + i * hA + a]) * Uq[r * nA + j * hA + c];
            MA[i][j][a * hA + c] = s;
        }
        for (int b = 0; b < hB; b++) for (int e = 0; e < hB; e++) {
            cpx s = 0.0;
            for (int r = 0; r < nB; r++) s += conj(Vp[r * nB + j * hB + b]) * Vq[r * nB + i * hB + e];
            MBc[i][j][b * hB + e] = s;
        }
    }
    if (reinit) {
        for (int k = 0; k < hA * hB; k++) {
            Xp[k] = is_complex ? (rng_n(rng) + I * rng_n(rng)) : rng_n(rng);
            Xq[k] = is_complex ? (rng_n(rng) + I * rng_n(rng)) : rng_n(rng);
        }
    }
    double n2 = 0.0;
    for (int k = 0; k < hA * hB; k++) n2 += creal(conj(Xp[k])*Xp[k] + conj(Xq[k])*Xq[k]);
    double sc = sqrt(2.0 / (n2 + 1e-30));
    for (int k = 0; k < hA * hB; k++) { Xp[k] *= sc; Xq[k] *= sc; }

    cpx Yp[MAX_H*MAX_H], Yq[MAX_H*MAX_H], tmp[MAX_H*MAX_H];
    double g2 = 2.0 * GAMMA;
    double shift = 3.0;
    double val = 0.0;
    for (int it = 0; it < iters; it++) {
        memset(Yp, 0, hA * hB * sizeof(cpx));
        memset(Yq, 0, hA * hB * sizeof(cpx));
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
            // Yp += MA[i][j] * Xq * MBc[i][j]^T
            for (int a = 0; a < hA; a++) for (int e = 0; e < hB; e++) {
                cpx s = 0.0;
                for (int c = 0; c < hA; c++) s += MA[i][j][a*hA+c] * Xq[c*hB+e];
                tmp[a*hB+e] = s;
            }
            for (int a = 0; a < hA; a++) for (int b = 0; b < hB; b++) {
                cpx s = 0.0;
                for (int e = 0; e < hB; e++) s += tmp[a*hB+e] * MBc[i][j][b*hB+e];
                Yp[a*hB+b] += s;
            }
            // Yq += MA[i][j]^dag * Xp * conj(MBc[i][j])
            for (int c = 0; c < hA; c++) for (int b = 0; b < hB; b++) {
                cpx s = 0.0;
                for (int a = 0; a < hA; a++) s += conj(MA[i][j][a*hA+c]) * Xp[a*hB+b];
                tmp[c*hB+b] = s;
            }
            for (int c = 0; c < hA; c++) for (int e = 0; e < hB; e++) {
                cpx s = 0.0;
                for (int b = 0; b < hB; b++) s += tmp[c*hB+b] * conj(MBc[i][j][b*hB+e]);
                Yq[c*hB+e] += s;
            }
        }
        // Add 2*gamma*(E^A X + X (E^B)^T)
        for (int a = 0; a < hA; a++) for (int b = 0; b < hB; b++) {
            cpx sp = 0.0, sq = 0.0;
            for (int c = 0; c < hA; c++) {
                sp += EpA[a*hA+c] * Xp[c*hB+b];
                sq += EqA[a*hA+c] * Xq[c*hB+b];
            }
            for (int e = 0; e < hB; e++) {
                sp += Xp[a*hB+e] * EpB[b*hB+e]; // (E^B)^T[e, b] = E^B[b, e]
                sq += Xq[a*hB+e] * EqB[b*hB+e];
            }
            Yp[a*hB+b] += g2 * sp;
            Yq[a*hB+b] += g2 * sq;
        }
        double dot = 0.0, nn = 0.0;
        for (int k = 0; k < hA * hB; k++) {
            dot += creal(conj(Xp[k])*Yp[k] + conj(Xq[k])*Yq[k]);
            Yp[k] += shift * Xp[k];
            Yq[k] += shift * Xq[k];
            nn += creal(conj(Yp[k])*Yp[k] + conj(Yq[k])*Yq[k]);
        }
        sc = sqrt(2.0 / (nn + 1e-30));
        double diff = 0.0;
        for (int k = 0; k < hA * hB; k++) {
            cpx np = Yp[k] * sc, nq = Yq[k] * sc;
            diff += creal(conj(np-Xp[k])*(np-Xp[k]) + conj(nq-Xq[k])*(nq-Xq[k]));
            Xp[k] = np; Xq[k] = nq;
        }
        val = 0.5 * dot; // since ||Xp||^2 + ||Xq||^2 = 2
        if (it >= 20 && diff < 1e-22) break;
    }
    return val;
}

// Compute exact f(U, V, X) and Euclidean gradients gUp, gUq, gVp, gVq (Wirtinger: df = Re sum conj(gU)*dU)
static double eval_fg_gen(int dA, int dB,
                          const cpx *Up, const cpx *Uq, const cpx *Vp, const cpx *Vq,
                          const cpx *Xp, const cpx *Xq,
                          cpx *gUp, cpx *gUq, cpx *gVp, cpx *gVq) {
    int hA = 2*dA, nA = 4*dA, hB = 2*dB, nB = 4*dB;
    double n = 0.0;
    for (int k = 0; k < hA*hB; k++) n += creal(conj(Xp[k])*Xp[k] + conj(Xq[k])*Xq[k]);
    n *= 0.5;
    double invn = 1.0 / n;

    // Hp_ij = Up_i Xp Vp_j^T, Hq_ij = Uq_j Xq Vq_i^T (each nA x nB)
    // Store just inside loop for zero memory bloat
    if (gUp) {
        memset(gUp, 0, nA*nA*sizeof(cpx));
        memset(gUq, 0, nA*nA*sizeof(cpx));
        memset(gVp, 0, nB*nB*sizeof(cpx));
        memset(gVq, 0, nB*nB*sizeof(cpx));
    }
    double rsum = 0.0;
    cpx t1[MAX_N*MAX_H], Hp[MAX_N*MAX_N], Hq[MAX_N*MAX_N], t2[MAX_N*MAX_H];
    for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
        // Hp = Up_i * Xp * Vp_j^T
        for (int r = 0; r < nA; r++) for (int b = 0; b < hB; b++) {
            cpx s = 0.0;
            for (int a = 0; a < hA; a++) s += Up[r*nA + i*hA + a] * Xp[a*hB + b];
            t1[r*hB + b] = s;
        }
        for (int r = 0; r < nA; r++) for (int c = 0; c < nB; c++) {
            cpx s = 0.0;
            for (int b = 0; b < hB; b++) s += t1[r*hB + b] * Vp[c*nB + j*hB + b];
            Hp[r*nB + c] = s;
        }
        // Hq = Uq_j * Xq * Vq_i^T
        for (int r = 0; r < nA; r++) for (int b = 0; b < hB; b++) {
            cpx s = 0.0;
            for (int a = 0; a < hA; a++) s += Uq[r*nA + j*hA + a] * Xq[a*hB + b];
            t1[r*hB + b] = s;
        }
        for (int r = 0; r < nA; r++) for (int c = 0; c < nB; c++) {
            cpx s = 0.0;
            for (int b = 0; b < hB; b++) s += t1[r*hB + b] * Vq[c*nB + i*hB + b];
            Hq[r*nB + c] = s;
            rsum += creal(conj(Hp[r*nB+c]) * Hq[r*nB+c]);
        }
        if (gUp) {
            // f_r = invn * Re sum <Hp, Hq>
            // gUp_i += invn * Hq * conj(Vp_j) * Xp^dag
            for (int r = 0; r < nA; r++) for (int b = 0; b < hB; b++) {
                cpx s = 0.0;
                for (int c = 0; c < nB; c++) s += Hq[r*nB+c] * conj(Vp[c*nB + j*hB + b]);
                t2[r*hB + b] = s;
            }
            for (int r = 0; r < nA; r++) for (int a = 0; a < hA; a++) {
                cpx s = 0.0;
                for (int b = 0; b < hB; b++) s += t2[r*hB + b] * conj(Xp[a*hB + b]);
                gUp[r*nA + i*hA + a] += invn * s;
            }
            // gUq_j += invn * Hp * conj(Vq_i) * Xq^dag
            for (int r = 0; r < nA; r++) for (int b = 0; b < hB; b++) {
                cpx s = 0.0;
                for (int c = 0; c < nB; c++) s += Hp[r*nB+c] * conj(Vq[c*nB + i*hB + b]);
                t2[r*hB + b] = s;
            }
            for (int r = 0; r < nA; r++) for (int a = 0; a < hA; a++) {
                cpx s = 0.0;
                for (int b = 0; b < hB; b++) s += t2[r*hB + b] * conj(Xq[a*hB + b]);
                gUq[r*nA + j*hA + a] += invn * s;
            }
            // gVp_j += invn * Hq^T * conj(Up_i) * conj(Xp)   [check: Re tr(Hp^dag Hq) = Re tr(Vp_j^T * (Hq^T conj(Up_i) conj(Xp))... wait:
            // d_Vp: Re tr(dVp_j^* * Xp^dag Up_i^dag Hq) = Re tr(dVp_j^* * conj(Hq^T ...))!
            // Let's do by index: conj(Hp[r,c])*Hq[r,c] has conj(Vp[c, j*hB+b]).
            // df = Re sum conj(dVp[c, j*hB+b]) * (invn * sum_{r,a} conj(Up[r,i*hA+a])*conj(Xp[a,b])*Hq[r,c])!
            cpx t3[MAX_N*MAX_H];
            for (int c = 0; c < nB; c++) for (int a = 0; a < hA; a++) {
                cpx s = 0.0;
                for (int r = 0; r < nA; r++) s += conj(Up[r*nA + i*hA + a]) * Hq[r*nB + c];
                t3[c*hA + a] = s;
            }
            for (int c = 0; c < nB; c++) for (int b = 0; b < hB; b++) {
                cpx s = 0.0;
                for (int a = 0; a < hA; a++) s += t3[c*hA + a] * conj(Xp[a*hB + b]);
                gVp[c*nB + j*hB + b] += invn * s;
            }
            // gVq_i: same with Hp, Uq_j, Xq
            for (int c = 0; c < nB; c++) for (int a = 0; a < hA; a++) {
                cpx s = 0.0;
                for (int r = 0; r < nA; r++) s += conj(Uq[r*nA + j*hA + a]) * Hp[r*nB + c];
                t3[c*hA + a] = s;
            }
            for (int c = 0; c < nB; c++) for (int b = 0; b < hB; b++) {
                cpx s = 0.0;
                for (int a = 0; a < hA; a++) s += t3[c*hA + a] * conj(Xq[a*hB + b]);
                gVq[c*nB + i*hB + b] += invn * s;
            }
        }
    }
    // 4*gamma*v = (gamma/n) * (||KpA Xp||^2 + ||KqA Xq||^2 + ||KpB Xp^T||^2 + ||KqB Xq^T||^2)
    double vsum = 0.0;
    double cg = GAMMA * invn;
    const cpx *Us[4] = {Up, Uq, Vp, Vq};
    cpx *gs[4] = {gUp, gUq, gVp, gVq};
    int ds[4] = {dA, dA, dB, dB};
    int q2s[4] = {0, 1, 1, 0};
    int is_B[4] = {0, 0, 1, 1};
    const cpx *Xs[4] = {Xp, Xq, Xp, Xq};
    for (int idx = 0; idx < 4; idx++) {
        int d = ds[idx], h = 2*d, nn = 4*d, ho = is_B[idx] ? hA : hB;
        cpx K[MAX_H*MAX_H];
        compute_K(d, Us[idx], q2s[idx], K);
        // Compute XX = X X^dag (or X^T conj(X) if B) and v term
        cpx M[MAX_H*MAX_H];
        for (int a = 0; a < h; a++) for (int b = 0; b < h; b++) {
            cpx s = 0.0;
            if (!is_B[idx]) {
                for (int o = 0; o < ho; o++) s += Xs[idx][a*ho+o] * conj(Xs[idx][b*ho+o]);
            } else {
                for (int o = 0; o < ho; o++) s += Xs[idx][o*h+a] * conj(Xs[idx][o*h+b]);
            }
            M[a*h+b] = s;
        }
        cpx KM[MAX_H*MAX_H];
        for (int f1 = 0; f1 < h; f1++) for (int b = 0; b < h; b++) {
            cpx s = 0.0;
            for (int a = 0; a < h; a++) s += K[f1*h+a] * M[a*h+b];
            KM[f1*h+b] = s;
            vsum += creal(s * conj(K[f1*h+b]));
        }
        if (gs[idx]) {
            // d(||K X||^2) = 2 Re tr(dK^dag * (K M)), and dK = 0.5 sum_i dU[row(i,f1), i*h+b]
            // So gU[row(i,f1), i*h+b] += cg * KM[f1, b]!
            for (int i = 0; i < 2; i++)
                for (int f1 = 0; f1 < h; f1++) {
                    int r = q2s[idx] ? tested_row_q2(d, i, f1) : tested_row_q1(d, i, f1);
                    for (int b = 0; b < h; b++) gs[idx][r*nn + i*h + b] += cg * KM[f1*h+b];
                }
        }
    }
    return invn * rsum + cg * vsum;
}

static int c_cayley(int n, int is_complex, const cpx *U, const cpx *gU, double eta, cpx *Unew, double *wnorm2_out) {
    // W = gU U^dag - U gU^dag (skew-Hermitian!)
    cpx W[MAX_N*MAX_N], M[MAX_N*MAX_N], B[MAX_N*MAX_N], Q[MAX_N*MAX_N];
    double wn2 = 0.0;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        cpx s = 0.0;
        for (int k = 0; k < n; k++) s += gU[i*n+k]*conj(U[j*n+k]) - U[i*n+k]*conj(gU[j*n+k]);
        if (!is_complex) s = creal(s);
        W[i*n+j] = s;
        wn2 += creal(s)*creal(s) + cimag(s)*cimag(s);
    }
    if (wnorm2_out) *wnorm2_out = 0.5 * wn2;
    double h = 0.5 * eta;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        cpx id = (i == j) ? 1.0 : 0.0;
        M[i*n+j] = id - h * W[i*n+j];
        B[i*n+j] = id + h * W[i*n+j];
    }
    if (!c_solve_lin(n, M, B, Q)) return 0;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        cpx s = 0.0;
        for (int k = 0; k < n; k++) s += Q[i*n+k] * U[k*n+j];
        Unew[i*n+j] = s;
    }
    return 1;
}

static void build_cubic_d2(cpx *Up, cpx *Uq, cpx *Vp, cpx *Vq) {
    // Patel/failures.tex Sec 5: m=4 (d=2), S swaps q1 and q2
    int perm8[8] = {0, 5, 1, 3, 4, 2, 6, 7};
    memset(Up, 0, 64*sizeof(cpx)); memset(Uq, 0, 64*sizeof(cpx));
    memset(Vp, 0, 64*sizeof(cpx)); memset(Vq, 0, 64*sizeof(cpx));
    int sw[8];
    for (int q1=0;q1<2;q1++) for (int q2=0;q2<2;q2++) for (int e=0;e<2;e++)
        sw[q1*4+q2*2+e] = q2*4+q1*2+e;
    // Up = Vq = A, Vp = Uq = S * A
    // Careful with column indexing! Our U_p cols are (i, f) = q1*4 + q2*2 + e, same as A.
    // For V_p and U_q (testing q2!), their col index (j, f) has f = (q1, e) => col = j*4 + q1*2 + e,
    // which corresponds to A's col = (j, q1, e) = sw[q1*4+j*2+e]? No: A's tested bit is slot 1 = j, free = (q1, e).
    // So in physical index r = (a1, a2, e), (S A)_{r, j*4+f} = A_{sw[r], j*4+f}!
    for (int c = 0; c < 8; c++) {
        int r = perm8[c];
        Up[r*8 + c] = 1.0;
        Vq[r*8 + c] = 1.0;
        Vp[sw[r]*8 + c] = 1.0;
        Uq[sw[r]*8 + c] = 1.0;
    }
}

static void self_test(void) {
    cpx Up[MAX_N*MAX_N], Uq[MAX_N*MAX_N], Vp[MAX_N*MAX_N], Vq[MAX_N*MAX_N];
    cpx Xp[MAX_H*MAX_H], Xq[MAX_H*MAX_H];
    rng_t rng; rng_seed(&rng, 777);
    build_cubic_d2(Up, Uq, Vp, Vq);
    double v1 = top_XpXq(2, 2, Up, Uq, Vp, Vq, Xp, Xq, 1500, 1, 0, &rng);
    printf("[SELF-TEST GEN] Cubic (2,2): s=%.15f (diff=%.3e)\n", v1, v1 - S_STAR);
    if (fabs(v1 - S_STAR) > 1e-8) { fprintf(stderr, "GEN SELF-TEST FAILED!\n"); exit(1); }

    // Complex finite-difference gradient check at (dA=2, dB=3)
    int dA=2, dB=3, hA=4, nA=8, hB=6, nB=12;
    rand_unitary(nA, 1, Up, &rng); rand_unitary(nA, 1, Uq, &rng);
    rand_unitary(nB, 1, Vp, &rng); rand_unitary(nB, 1, Vq, &rng);
    for (int k = 0; k < hA*hB; k++) { Xp[k] = rng_n(&rng)+I*rng_n(&rng); Xq[k] = rng_n(&rng)+I*rng_n(&rng); }
    cpx gUp[MAX_N*MAX_N], gUq[MAX_N*MAX_N], gVp[MAX_N*MAX_N], gVq[MAX_N*MAX_N];
    eval_fg_gen(dA, dB, Up, Uq, Vp, Vq, Xp, Xq, gUp, gUq, gVp, gVq);
    cpx U2[MAX_N*MAX_N];
    double wn2 = 0.0, eps = 1e-7;
    const char *names[4] = {"Up", "Uq", "Vp", "Vq"};
    cpx *Us[4] = {Up, Uq, Vp, Vq};
    cpx *gs[4] = {gUp, gUq, gVp, gVq};
    int ns[4] = {nA, nA, nB, nB};
    for (int w = 0; w < 4; w++) {
        cpx orig[MAX_N*MAX_N];
        memcpy(orig, Us[w], ns[w]*ns[w]*sizeof(cpx));
        c_cayley(ns[w], 1, orig, gs[w], eps, Us[w], &wn2);
        double fp = eval_fg_gen(dA, dB, Up, Uq, Vp, Vq, Xp, Xq, NULL, NULL, NULL, NULL);
        c_cayley(ns[w], 1, orig, gs[w], -eps, Us[w], NULL);
        double fm = eval_fg_gen(dA, dB, Up, Uq, Vp, Vq, Xp, Xq, NULL, NULL, NULL, NULL);
        memcpy(Us[w], orig, ns[w]*ns[w]*sizeof(cpx));
        double fd = (fp - fm) / (2.0 * eps);
        printf("[SELF-TEST GEN] Grad %s: fd=%.10f an=%.10f rel=%.3e\n", names[w], fd, wn2, fabs(fd-wn2)/(fabs(wn2)+1e-12));
        if (fabs(fd - wn2) / (fabs(wn2) + 1e-12) > 1e-5) { fprintf(stderr, "GEN GRAD FAIL %s!\n", names[w]); exit(1); }
    }
    (void)U2;
    // Also check eval_fg_gen == top_XpXq on cubic (2,2)
    build_cubic_d2(Up, Uq, Vp, Vq);
    v1 = top_XpXq(2, 2, Up, Uq, Vp, Vq, Xp, Xq, 1500, 1, 0, &rng);
    double v2 = eval_fg_gen(2, 2, Up, Uq, Vp, Vq, Xp, Xq, NULL, NULL, NULL, NULL);
    printf("[SELF-TEST GEN] eval_fg_gen vs top_XpXq diff=%.3e\n", fabs(v1 - v2));
    rand_unitary(nA, 1, Up, &rng); rand_unitary(nA, 1, Uq, &rng);
    rand_unitary(nB, 1, Vp, &rng); rand_unitary(nB, 1, Vq, &rng);
    double vc1 = top_XpXq(dA, dB, Up, Uq, Vp, Vq, Xp, Xq, 400, 1, 1, &rng);
    double vc2 = eval_fg_gen(dA, dB, Up, Uq, Vp, Vq, Xp, Xq, NULL, NULL, NULL, NULL);
    printf("[SELF-TEST GEN] COMPLEX (2,3) top_XpXq vs eval_fg_gen: %.12f vs %.12f (diff=%.3e)\n", vc1, vc2, fabs(vc1-vc2));
    if (fabs(vc1 - vc2) > 1e-9) { fprintf(stderr, "COMPLEX CONSISTENCY FAIL!\n"); exit(1); }
}

typedef struct {
    int tid, dA, dB, is_complex, trials, iters;
    uint64_t seed;
    double best_val;
    cpx Ubest[4][MAX_N*MAX_N],Xbest[2][MAX_H*MAX_H];
} gworker_t;

static pthread_mutex_t g_mtx = PTHREAD_MUTEX_INITIALIZER;
static double g_best = 0.0;
static int g_hits = 0;

static void *run_gworker(void *arg) {
    gworker_t *w = (gworker_t *)arg;
    rng_t rng; rng_seed(&rng, w->seed);
    int dA=w->dA, dB=w->dB, hA=2*dA, nA=4*dA, hB=2*dB, nB=4*dB, ic=w->is_complex;
    cpx Up[MAX_N*MAX_N], Uq[MAX_N*MAX_N], Vp[MAX_N*MAX_N], Vq[MAX_N*MAX_N];
    cpx Up2[MAX_N*MAX_N], Uq2[MAX_N*MAX_N], Vp2[MAX_N*MAX_N], Vq2[MAX_N*MAX_N];
    cpx gUp[MAX_N*MAX_N], gUq[MAX_N*MAX_N], gVp[MAX_N*MAX_N], gVq[MAX_N*MAX_N];
    cpx Xp[MAX_H*MAX_H], Xq[MAX_H*MAX_H];
    w->best_val = -1e9;
    for (int tr = 0; tr < w->trials; tr++) {
        rand_unitary(nA, ic, Up, &rng); rand_unitary(nA, ic, Uq, &rng);
        rand_unitary(nB, ic, Vp, &rng); rand_unitary(nB, ic, Vq, &rng);
        if (tr % 3 == 1 && dA >= 2 && dB >= 2) {
            // Embed exact (2,2) cubic strategy + random complex/real perturbation!
            memset(Up, 0, nA*nA*sizeof(cpx)); memset(Uq, 0, nA*nA*sizeof(cpx));
            memset(Vp, 0, nB*nB*sizeof(cpx)); memset(Vq, 0, nB*nB*sizeof(cpx));
            for (int r = 0; r < nA; r++) Up[r*nA+r] = Uq[r*nA+r] = 1.0;
            for (int r = 0; r < nB; r++) Vp[r*nB+r] = Vq[r*nB+r] = 1.0;
            int p8[8] = {0, 5, 1, 3, 4, 2, 6, 7};
            for (int q1=0;q1<2;q1++) for (int q2=0;q2<2;q2++) for (int e=0;e<2;e++) {
                int cA = q1*hA + q2*dA + e, cB = q1*hB + q2*dB + e;
                int c8 = q1*4 + q2*2 + e, r8 = p8[c8];
                int rq1 = r8/4, rq2 = (r8/2)%2, re = r8%2;
                int rA = rq1*hA + rq2*dA + re, srA = rq2*hA + rq1*dA + re;
                int rB = rq1*hB + rq2*dB + re, srB = rq2*hB + rq1*dB + re;
                Up[cA*nA+cA] = Uq[cA*nA+cA] = 0.0;
                Vp[cB*nB+cB] = Vq[cB*nB+cB] = 0.0;
            }
            for (int q1=0;q1<2;q1++) for (int q2=0;q2<2;q2++) for (int e=0;e<2;e++) {
                int cA = q1*hA + q2*dA + e, cB = q1*hB + q2*dB + e;
                int c8 = q1*4 + q2*2 + e, r8 = p8[c8];
                int rq1 = r8/4, rq2 = (r8/2)%2, re = r8%2;
                int rA = rq1*hA + rq2*dA + re, srA = rq2*hA + rq1*dA + re;
                int rB = rq1*hB + rq2*dB + re, srB = rq2*hB + rq1*dB + re;
                Up[rA*nA+cA] = 1.0; Uq[srA*nA+cA] = 1.0;
                Vp[srB*nB+cB] = 1.0; Vq[rB*nB+cB] = 1.0;
            }
            double amp = (tr < 6) ? 0.03 : (0.08 + 0.5 * rng_u(&rng));
            for (int k = 0; k < nA*nA; k++) {
                Up[k] += amp * (ic ? (rng_n(&rng)+I*rng_n(&rng)) : rng_n(&rng));
                Uq[k] += amp * (ic ? (rng_n(&rng)+I*rng_n(&rng)) : rng_n(&rng));
            }
            for (int k = 0; k < nB*nB; k++) {
                Vp[k] += amp * (ic ? (rng_n(&rng)+I*rng_n(&rng)) : rng_n(&rng));
                Vq[k] += amp * (ic ? (rng_n(&rng)+I*rng_n(&rng)) : rng_n(&rng));
            }
            reunit(nA, ic, Up); reunit(nA, ic, Uq); reunit(nB, ic, Vp); reunit(nB, ic, Vq);
        }
        double cur = top_XpXq(dA, dB, Up, Uq, Vp, Vq, Xp, Xq, 90, 1, ic, &rng);
        double eta = 0.25;
        for (int it = 0; it < w->iters; it++) {
            double f0 = eval_fg_gen(dA, dB, Up, Uq, Vp, Vq, Xp, Xq, gUp, gUq, gVp, gVq);
            double w1=0,w2=0,w3=0,w4=0;
            // Compute total directional deriv
            c_cayley(nA, ic, Up, gUp, 0.0, Up2, &w1);
            c_cayley(nA, ic, Uq, gUq, 0.0, Uq2, &w2);
            c_cayley(nB, ic, Vp, gVp, 0.0, Vp2, &w3);
            c_cayley(nB, ic, Vq, gVq, 0.0, Vq2, &w4);
            double dir = w1+w2+w3+w4;
            if (dir < 1e-18) break;
            int acc = 0;
            double step = eta;
            for (int ls = 0; ls < 12; ls++) {
                if (c_cayley(nA, ic, Up, gUp, step, Up2, NULL) &&
                    c_cayley(nA, ic, Uq, gUq, step, Uq2, NULL) &&
                    c_cayley(nB, ic, Vp, gVp, step, Vp2, NULL) &&
                    c_cayley(nB, ic, Vq, gVq, step, Vq2, NULL)) {
                    double f2 = eval_fg_gen(dA, dB, Up2, Uq2, Vp2, Vq2, Xp, Xq, NULL, NULL, NULL, NULL);
                    if (f2 > f0 + 1e-5 * step * dir) {
                        memcpy(Up, Up2, nA*nA*sizeof(cpx)); memcpy(Uq, Uq2, nA*nA*sizeof(cpx));
                        memcpy(Vp, Vp2, nB*nB*sizeof(cpx)); memcpy(Vq, Vq2, nB*nB*sizeof(cpx));
                        acc = 1; eta = fmin(step * 1.35, 2.0); break;
                    }
                }
                step *= 0.5;
            }
            if (!acc) { eta *= 0.25; if (eta < 1e-7) break; }
            if ((it % 3) == 0 || !acc || it == w->iters - 1) {
                if ((it % 30) == 29) { reunit(nA,ic,Up); reunit(nA,ic,Uq); reunit(nB,ic,Vp); reunit(nB,ic,Vq); }
                cur = top_XpXq(dA, dB, Up, Uq, Vp, Vq, Xp, Xq, 60, 0, ic, &rng);
            }
        }
        cur = top_XpXq(dA, dB, Up, Uq, Vp, Vq, Xp, Xq, 250, 0, ic, &rng);
        cur=eval_fg_gen(dA,dB,Up,Uq,Vp,Vq,Xp,Xq,NULL,NULL,NULL,NULL);
        if(!isfinite(cur))abort();
        if(cur>w->best_val) {
            w->best_val=cur;
            memcpy(w->Ubest[0],Up,nA*nA*sizeof(cpx)); memcpy(w->Ubest[1],Uq,nA*nA*sizeof(cpx));
            memcpy(w->Ubest[2],Vp,nB*nB*sizeof(cpx)); memcpy(w->Ubest[3],Vq,nB*nB*sizeof(cpx));
            memcpy(w->Xbest[0],Xp,hA*hB*sizeof(cpx)); memcpy(w->Xbest[1],Xq,hA*hB*sizeof(cpx));
        }
        if (cur > S_STAR + 1e-10) {
            pthread_mutex_lock(&g_mtx);
            if (cur > g_best) {
                g_best = cur; g_hits++;
                printf("!!! GEN HIT ABOVE S_STAR !!! (%d,%d) complex=%d s=%.15f proxy=%.15f\n",
                       dA, dB, ic, cur, (4.0+cur)/16.0);
                fflush(stdout);
                FILE *fp = fopen("BEST_HIT_GEN.txt", "w");
                if (fp) {
                    fprintf(fp, "dA=%d dB=%d complex=%d s=%.17g proxy=%.17g\n", dA, dB, ic, cur, (4.0+cur)/16.0);
                    const cpx *Us[4] = {Up, Uq, Vp, Vq}; int ns[4] = {nA, nA, nB, nB};
                    const char *nm[4] = {"Up", "Uq", "Vp", "Vq"};
                    for (int u = 0; u < 4; u++) {
                        fprintf(fp, "%s=\n", nm[u]);
                        for (int r = 0; r < ns[u]; r++)
                            for (int c = 0; c < ns[u]; c++)
                                fprintf(fp, "%.17g,%.17g%c", creal(Us[u][r*ns[u]+c]), cimag(Us[u][r*ns[u]+c]), c+1==ns[u]?'\n':' ');
                    }
                    fprintf(fp, "Xp=\n");
                    for (int r = 0; r < hA; r++) for (int c = 0; c < hB; c++)
                        fprintf(fp, "%.17g,%.17g%c", creal(Xp[r*hB+c]), cimag(Xp[r*hB+c]), c+1==hB?'\n':' ');
                    fprintf(fp, "Xq=\n");
                    for (int r = 0; r < hA; r++) for (int c = 0; c < hB; c++)
                        fprintf(fp, "%.17g,%.17g%c", creal(Xq[r*hB+c]), cimag(Xq[r*hB+c]), c+1==hB?'\n':' ');
                    fclose(fp);
                }
            }
            pthread_mutex_unlock(&g_mtx);
        }
    }
    return NULL;
}

static void run_gbatch(int dA, int dB, int ic, int nt, int trials_per_t, int iters, uint64_t seed0) {
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    pthread_t th[64]; gworker_t wk[64];
    for (int t = 0; t < nt; t++) {
        wk[t].tid=t; wk[t].dA=dA; wk[t].dB=dB; wk[t].is_complex=ic;
        wk[t].trials=trials_per_t; wk[t].iters=iters;
        wk[t].seed=seed0 + (uint64_t)t*0x9e3779b97f4a7c15ULL + (uint64_t)(dA*31+dB*97+ic*193)*1315423911ULL;
        pthread_create(&th[t], NULL, run_gworker, &wk[t]);
    }
    double best = -1e9;
    for (int t = 0; t < nt; t++) { pthread_join(th[t], NULL); if (wk[t].best_val > best) best = wk[t].best_val; }
    const char *prefix=getenv("RESULT_PREFIX");
    if(prefix) {
       int bt=0;while(bt<nt && wk[bt].best_val!=best)bt++; if(bt==nt)abort();
       char dest[500];snprintf(dest,sizeof(dest),"%s_gen_%d%d_%d_%llu.txt",prefix,dA,dB,ic,(unsigned long long)seed0);
       FILE *f=fopen(dest,"w"); if(!f)abort();
       fprintf(f,"%d %d %d %d %d %llu %.17g\n",dA,dB,ic,nt*trials_per_t,iters,(unsigned long long)seed0,best);
       for(int t=0;t<6;t++) {
         int count=t<2?16*dA*dA:t<4?16*dB*dB:4*dA*dB;
         const cpx *u=t<4?wk[bt].Ubest[t]:wk[bt].Xbest[t-4];
         for(int i=0;i<count;i++)fprintf(f,"%.17g %.17g\n",creal(u[i]),cimag(u[i]));
       }
       fclose(f);
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (t1.tv_sec - t0.tv_sec) + 1e-9*(t1.tv_nsec - t0.tv_nsec);
    printf("[gen-%s] (%d,%d) total=%4d best_s=%.12f (diff_star=%+.3e) proxy=%.12f time=%.1fs\n",
           ic?"C":"R", dA, dB, nt*trials_per_t, best, best - S_STAR, (4.0+best)/16.0, dt);
    fflush(stdout);
}

int main(int argc, char **argv) {
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), BELOW_NORMAL_PRIORITY_CLASS);
#endif
    self_test();
    if(argc==2 && !strcmp(argv[1],"test"))return 0;
    if(argc==8){
       int nt=atoi(argv[1]),dA=atoi(argv[2]),dB=atoi(argv[3]);
       if(nt<1||nt>3||dA<2||dB<2||dA>MAX_D||dB>MAX_D)return 2;
       run_gbatch(dA,dB,atoi(argv[4]),nt,atoi(argv[5]),atoi(argv[6]),strtoull(argv[7],NULL,10));return 0;
    }
    int nt = (argc > 1) ? atoi(argv[1]) : 1;
    if (nt < 1) nt = 1; if (nt > 3) nt = 3;
    printf("\nRunning unrestricted 4-unitary search on %d threads\n\n", nt);
    run_gbatch(2, 2, 0, nt, 20, 200, 101);
    run_gbatch(2, 2, 1, nt, 20, 200, 102);
    run_gbatch(2, 3, 1, nt, 15, 180, 201);
    run_gbatch(3, 3, 0, nt, 15, 180, 301);
    run_gbatch(3, 3, 1, nt, 12, 180, 302);
    run_gbatch(3, 4, 1, nt,  8, 160, 401);
    run_gbatch(4, 4, 0, nt,  8, 160, 501);
    run_gbatch(4, 4, 1, nt,  6, 150, 502);
    printf("\nDONE GEN. g_hits=%d\n", g_hits);
    return 0;
}

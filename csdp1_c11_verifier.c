/* =============================================================================
 * Calistra Standalone Zero-Dependency ISO C11 Verifier for `.csdp1` Proof Packs
 * =============================================================================
 * ZERO Calistra headers, ZERO C++, ZERO GMP/MPFR, ZERO external libraries!
 * Compiles standalone with any ISO C11 compiler:
 *   cc -O2 -std=c11 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off \
 *       csdp1_c11_verifier.c -o csdp1_c11_verifier -lm
 *
 * Independently verifies BOTH `.csdp1` proof pack modes using completely
 * independent ISO C11 212-bit Quad-Double Interval (QDI) arithmetic with
 * bit-exact IEEE-754 binary64 `uint64_t` outward rounding (`rd_up` / `rd_dn`):
 *   - Mode 1 (3D Conformal Bootstrap Exclusion):
 *       1. Verifies BLAKE3-64 (`c11_blake3_64`) payload integrity & finiteness of all 4-limb QDs.
 *       2. Independently computes outward-rounded `alpha . V_id` -> proves lo > 0.
 *       3. Independently certifies EVERY SOS Gram matrix `Y0 > 0`, `Y1 > 0`
 *          strictly PD via outward-rounded QDI Cholesky / Rump-Gershgorin
 *          congruence with exact power-of-two equilibration.
 *       4. Independently verifies polynomial matrix identity LHS(x_k) == RHS(x_k)
 *          at all sample points within strict margin < minGram * 1e-6.
 *   - Mode 2 (Certified 2-RDM Ground-State Energy Lower Bound):
 *       1. Verifies BLAKE3-64 (`c11_blake3_64`) integrity & non-negativity of all shift deltas.
 *       2. Independently reconstructs EVERY dual slack `S_j(y) + delta_j * I`
 *          from `(C_j, A_{ja}, y, delta_j)` in outward-rounded 212-bit QDI.
 *       3. Certifies EVERY block strictly PD via outward QDI Cholesky / Rump.
 *       4. Accepts a finite header claim at or below the finite outward lower
 *          endpoint. Exact hexadecimal output preserves both binary64 values.
 *   - `--tamper-test` checks rejection of a negative Gram/slack diagonal.
 *   - `--claim-test` replays a Mode-2 archive with boundary claims.
 * ============================================================================= */

#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

static double now_us(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e6 + (double)ts.tv_nsec * 1e-3;
}

static void* xmalloc(size_t n) {
    void* p = malloc(n ? n : 1u);
    if (!p) { fprintf(stderr, "csdp1_c11_verifier: OOM\n"); exit(2); }
    return p;
}

static void* xcalloc(size_t n, size_t sz) {
    void* p = calloc(n ? n : 1u, sz);
    if (!p) { fprintf(stderr, "csdp1_c11_verifier: OOM\n"); exit(2); }
    return p;
}

/* =============================================================================
 * 1. Independent ISO C11 Strict Outward Rounding & 212-Bit QD / QDI Arithmetic
 * ============================================================================= */

static inline double rd_up(double x) {
    if (!isfinite(x)) return INFINITY;
    uint64_t u = 1u;
    if (x != 0.0) {
        memcpy(&u, &x, sizeof(u));
        u = (x > 0.0) ? (u + 1u) : (u - 1u);
    }
    double r = 0.0;
    memcpy(&r, &u, sizeof(r));
    return r;
}

static inline double rd_dn(double x) {
    if (!isfinite(x)) return -INFINITY;
    uint64_t u = (UINT64_C(1) << 63) | UINT64_C(1);
    if (x != 0.0) {
        memcpy(&u, &x, sizeof(u));
        u = (x > 0.0) ? (u - 1u) : (u + 1u);
    }
    double r = 0.0;
    memcpy(&r, &u, sizeof(r));
    return r;
}

static double add_up(double a, double b) {
    if (a == 0.0 && !isnan(b)) return b;
    if (b == 0.0 && !isnan(a)) return a;
    return rd_up(a + b);
}

static double add_dn(double a, double b) {
    if (a == 0.0 && !isnan(b)) return b;
    if (b == 0.0 && !isnan(a)) return a;
    return rd_dn(a + b);
}

typedef struct {
    double c[4];
} C11QD;

static C11QD cqd_zero(void) { C11QD r = {{0.0, 0.0, 0.0, 0.0}}; return r; }
static C11QD cqd_from_d(double x) { C11QD r = {{x, 0.0, 0.0, 0.0}}; return r; }
static C11QD cqd_neg(C11QD a) { C11QD r = {{-a.c[0], -a.c[1], -a.c[2], -a.c[3]}}; return r; }
static bool cqd_finite(C11QD a) {
    return isfinite(a.c[0]) && isfinite(a.c[1]) && isfinite(a.c[2]) && isfinite(a.c[3]);
}
static C11QD cqd_ldexp(C11QD a, int sh) {
    C11QD r = {{ldexp(a.c[0], sh), ldexp(a.c[1], sh), ldexp(a.c[2], sh), ldexp(a.c[3], sh)}};
    return r;
}

static void c_two_sum(double a, double b, double* s, double* e) {
    double sum = a + b;
    double v = sum - a;
    *s = sum;
    *e = (a - (sum - v)) + (b - v);
}

static void c_two_prod(double a, double b, double* p, double* e) {
    double prod = a * b;
    *p = prod;
    *e = fma(a, b, -prod);
}

static C11QD cqd_renorm5(double c0, double c1, double c2, double c3, double c4) {
    double s, a0, a1, a2, a3, a4;
    c_two_sum(c3, c4, &s, &a4);
    c_two_sum(c2, s, &s, &a3);
    c_two_sum(c1, s, &s, &a2);
    c_two_sum(c0, s, &a0, &a1);

    double arr[5] = {a0, a1, a2, a3, a4};
    double out[4] = {0.0, 0.0, 0.0, 0.0};
    int k = 0;
    double cur = arr[0];
    for (int i = 1; i < 5; ++i) {
        double e = 0.0;
        c_two_sum(cur, arr[i], &s, &e);
        if (e != 0.0) {
            if (k < 4) out[k++] = s;
            cur = e;
        } else {
            cur = s;
        }
    }
    if (k < 4) out[k++] = cur;
    C11QD r = {{out[0], out[1], out[2], out[3]}};
    return r;
}

static C11QD cqd_grow(C11QD a, double x) {
    double s0, e0, s1, e1, s2, e2, s3, e3;
    c_two_sum(a.c[0], x, &s0, &e0);
    c_two_sum(a.c[1], e0, &s1, &e1);
    c_two_sum(a.c[2], e1, &s2, &e2);
    c_two_sum(a.c[3], e2, &s3, &e3);
    return cqd_renorm5(s0, s1, s2, s3, e3);
}

static C11QD cqd_add(C11QD a, C11QD b) {
    C11QD r = cqd_grow(a, b.c[0]);
    r = cqd_grow(r, b.c[1]);
    r = cqd_grow(r, b.c[2]);
    r = cqd_grow(r, b.c[3]);
    return r;
}

static C11QD cqd_sub(C11QD a, C11QD b) { return cqd_add(a, cqd_neg(b)); }

static C11QD cqd_mul(C11QD a, C11QD b) {
    double p, e;
    c_two_prod(a.c[0], b.c[0], &p, &e);
    C11QD z = {{p, e, 0.0, 0.0}};
    const int idxA[9] = {0, 1, 0, 1, 2, 0, 1, 2, 3};
    const int idxB[9] = {1, 0, 2, 1, 0, 3, 2, 1, 0};
    double tail = 0.0;
    for (int k = 0; k < 9; ++k) {
        c_two_prod(a.c[idxA[k]], b.c[idxB[k]], &p, &e);
        z = cqd_grow(z, p);
        if (k < 5) z = cqd_grow(z, e);
        else tail += e;
    }
    tail += a.c[1] * b.c[3] + a.c[2] * b.c[2] + a.c[3] * b.c[1];
    return cqd_grow(z, tail);
}

static C11QD cqd_mul_d(C11QD a, double b) {
    return cqd_mul(a, cqd_from_d(b));
}

static C11QD cqd_div(C11QD a, C11QD b) {
    double q0 = a.c[0] / b.c[0];
    C11QD r = cqd_sub(a, cqd_mul_d(b, q0));
    double q1 = r.c[0] / b.c[0];
    r = cqd_sub(r, cqd_mul_d(b, q1));
    double q2 = r.c[0] / b.c[0];
    r = cqd_sub(r, cqd_mul_d(b, q2));
    double q3 = r.c[0] / b.c[0];
    r = cqd_sub(r, cqd_mul_d(b, q3));
    double q4 = r.c[0] / b.c[0];
    return cqd_renorm5(q0, q1, q2, q3, q4);
}

static C11QD cqd_sqrt(C11QD a) {
    if (a.c[0] <= 0.0) return cqd_zero();
    C11QD x = cqd_from_d(1.0 / sqrt(a.c[0]));
    C11QD half = cqd_from_d(0.5);
    C11QD three = cqd_from_d(3.0);
    for (int it = 0; it < 3; ++it) {
        C11QD ax2 = cqd_mul(a, cqd_mul(x, x));
        x = cqd_mul(x, cqd_mul(half, cqd_sub(three, ax2)));
    }
    return cqd_mul(a, x);
}

/* Outward-rounded 212-bit QDI = [mid - rad, mid + rad] */
typedef struct {
    C11QD mid;
    double rad;
} C11QDI;

static const double kC11QdRelErr = 1.0e-59; /* conservative > 2^14 * 2^-212 */

static C11QDI cqdi_pt(C11QD v) { C11QDI r = {v, 0.0}; return r; }
static C11QDI cqdi_zero(void) { return cqdi_pt(cqd_zero()); }
static bool cqdi_finite(C11QDI a) { return cqd_finite(a.mid) && isfinite(a.rad) && a.rad >= 0.0; }

static double cqdi_lo(C11QDI a) {
    double lo = a.mid.c[0];
    lo = add_dn(lo, a.mid.c[1]);
    lo = add_dn(lo, a.mid.c[2]);
    lo = add_dn(lo, a.mid.c[3]);
    return add_dn(lo, -a.rad);
}

static double cqdi_hi(C11QDI a) {
    double hi = a.mid.c[0];
    hi = add_up(hi, a.mid.c[1]);
    hi = add_up(hi, a.mid.c[2]);
    hi = add_up(hi, a.mid.c[3]);
    return add_up(hi, a.rad);
}

static double cqdi_max_abs(C11QDI a) {
    double l = fabs(cqdi_lo(a));
    double h = fabs(cqdi_hi(a));
    return l >= h ? l : h;
}

static C11QDI cqdi_add(C11QDI a, C11QDI b) {
    if (!cqdi_finite(a) || !cqdi_finite(b)) { C11QDI bad = {cqd_zero(), INFINITY}; return bad; }
    C11QD m = cqd_add(a.mid, b.mid);
    double sc = add_up(add_up(fabs(a.mid.c[0]), fabs(b.mid.c[0])), fabs(m.c[0]));
    double re = add_up(rd_up(sc * kC11QdRelErr), 1e-300);
    double r = add_up(add_up(a.rad, b.rad), re);
    C11QDI out = {m, r};
    return out;
}

static C11QDI cqdi_sub(C11QDI a, C11QDI b) {
    C11QDI nb = {cqd_neg(b.mid), b.rad};
    return cqdi_add(a, nb);
}

static C11QDI cqdi_mul(C11QDI a, C11QDI b) {
    if (!cqdi_finite(a) || !cqdi_finite(b)) { C11QDI bad = {cqd_zero(), INFINITY}; return bad; }
    C11QD m = cqd_mul(a.mid, b.mid);
    double absA = add_up(fabs(a.mid.c[0]), add_up(fabs(a.mid.c[1]), add_up(fabs(a.mid.c[2]), fabs(a.mid.c[3]))));
    double absB = add_up(fabs(b.mid.c[0]), add_up(fabs(b.mid.c[1]), add_up(fabs(b.mid.c[2]), fabs(b.mid.c[3]))));
    double c1 = rd_up(absA * b.rad);
    double c2 = rd_up(absB * a.rad);
    double c3 = rd_up(a.rad * b.rad);
    double re = add_up(rd_up(rd_up(absA * absB) * kC11QdRelErr), 1e-300);
    double r = add_up(add_up(c1, c2), add_up(c3, re));
    C11QDI out = {m, r};
    return out;
}

static bool cqdi_div(C11QDI a, C11QDI b, C11QDI* out) {
    if (!cqdi_finite(a) || !cqdi_finite(b)) return false;
    double bLo = cqdi_lo(b), bHi = cqdi_hi(b);
    if (bLo <= 0.0 && bHi >= 0.0) return false;
    double minB = (bLo > 0.0) ? bLo : -bHi;
    C11QD q = cqd_div(a.mid, b.mid);
    C11QDI diff = cqdi_sub(a, cqdi_mul(cqdi_pt(q), b));
    double r = add_up(rd_up(cqdi_max_abs(diff) / minB), 1e-300);
    if (!isfinite(r)) return false;
    out->mid = q; out->rad = r;
    return true;
}

static bool cqdi_sqrt(C11QDI a, C11QDI* out) {
    if (!cqdi_finite(a)) return false;
    double aLo = cqdi_lo(a);
    if (aLo <= 0.0) return false;
    C11QD s = cqd_sqrt(a.mid);
    C11QDI diff = cqdi_sub(a, cqdi_mul(cqdi_pt(s), cqdi_pt(s)));
    double denom = add_dn(cqdi_lo(cqdi_pt(s)), rd_dn(sqrt(aLo)));
    if (denom <= 0.0) return false;
    double r = add_up(rd_up(cqdi_max_abs(diff) / denom), 1e-300);
    if (!isfinite(r)) return false;
    out->mid = s; out->rad = r;
    return true;
}

/* =============================================================================
 * 2. Independent Outward Cholesky & Rump-Sylvester-Gershgorin PSD Verifier
 * ============================================================================= */

static inline bool cqdi_is_exact_zero(C11QDI a) {
    return a.mid.c[0] == 0.0 && a.mid.c[1] == 0.0 && a.mid.c[2] == 0.0 &&
           a.mid.c[3] == 0.0 && a.rad == 0.0;
}

static bool verify_psd_cholesky_c11(uint32_t n, const C11QDI* A, double* minMarginOut) {
    if (n == 0u) { *minMarginOut = 1.0; return true; }
    int* eq = (int*)xcalloc(n, sizeof(int));
    for (uint32_t i = 0u; i < n; ++i) {
        double dLo = cqdi_lo(A[(size_t)i * n + i]);
        if (!isfinite(dLo) || dLo <= 0.0) { free(eq); return false; }
        int e = 0;
        (void)frexp(dLo, &e);
        int sh = -(e / 2);
        if (sh < -300) sh = -300;
        if (sh > 300) sh = 300;
        eq[i] = sh;
    }
    C11QDI* L = (C11QDI*)xcalloc((size_t)n * n, sizeof(C11QDI));
    double minP = INFINITY;
    bool ok = true;
    for (uint32_t i = 0u; i < n && ok; ++i) {
        for (uint32_t j = 0u; j < i && ok; ++j) {
            C11QDI raw = A[(size_t)i * n + j];
            int sh = eq[i] + eq[j];
            C11QDI sum = {cqd_ldexp(raw.mid, sh), ldexp(raw.rad, sh)};
            for (uint32_t k = 0u; k < j; ++k) {
                C11QDI lik = L[(size_t)i * n + k];
                C11QDI ljk = L[(size_t)j * n + k];
                if (cqdi_is_exact_zero(lik)) {
                    if (!cqdi_finite(ljk)) { ok = false; break; }
                    continue;
                }
                if (cqdi_is_exact_zero(ljk)) {
                    if (!cqdi_finite(lik)) { ok = false; break; }
                    continue;
                }
                sum = cqdi_sub(sum, cqdi_mul(lik, ljk));
            }
            if (!ok) break;
            if (cqdi_is_exact_zero(sum)) {
                L[(size_t)i * n + j] = cqdi_zero();
            } else if (!cqdi_div(sum, L[(size_t)j * n + j], &L[(size_t)i * n + j])) {
                ok = false;
            }
        }
        if (!ok) break;
        C11QDI rawD = A[(size_t)i * n + i];
        int shD = 2 * eq[i];
        C11QDI diag = {cqd_ldexp(rawD.mid, shD), ldexp(rawD.rad, shD)};
        for (uint32_t k = 0u; k < i; ++k) {
            C11QDI lik = L[(size_t)i * n + k];
            if (cqdi_is_exact_zero(lik)) continue;
            diag = cqdi_sub(diag, cqdi_mul(lik, lik));
        }
        double dLo = cqdi_lo(diag);
        if (!isfinite(dLo) || dLo <= 0.0) { ok = false; break; }
        if (!cqdi_sqrt(diag, &L[(size_t)i * n + i]) || cqdi_lo(L[(size_t)i * n + i]) <= 0.0) {
            ok = false; break;
        }
        if (dLo < minP) minP = dLo;
    }
    free(L);
    free(eq);
    if (ok) *minMarginOut = minP;
    return ok;
}

static bool verify_psd_rump_c11(uint32_t n, const C11QDI* A, double* minMarginOut) {
    if (n == 0u) { *minMarginOut = 1.0; return true; }
    int* eq = (int*)xcalloc(n, sizeof(int));
    for (uint32_t i = 0u; i < n; ++i) {
        double dLo = cqdi_lo(A[(size_t)i * n + i]);
        if (!isfinite(dLo) || dLo <= 0.0) { free(eq); return false; }
        int e = 0;
        (void)frexp(dLo, &e);
        int sh = -(e / 2);
        if (sh < -300) sh = -300;
        if (sh > 300) sh = 300;
        eq[i] = sh;
    }

    size_t n2 = (size_t)n * n;
    C11QDI* At = (C11QDI*)xcalloc(n2, sizeof(C11QDI));
    C11QD* Lh = (C11QD*)xcalloc(n2, sizeof(C11QD));
    for (uint32_t i = 0u; i < n; ++i) {
        for (uint32_t j = 0u; j <= i; ++j) {
            int sh = eq[i] + eq[j];
            C11QDI raw = A[(size_t)i * n + j];
            C11QDI sc = {cqd_ldexp(raw.mid, sh), ldexp(raw.rad, sh)};
            At[(size_t)i * n + j] = At[(size_t)j * n + i] = sc;
            Lh[(size_t)i * n + j] = Lh[(size_t)j * n + i] = sc.mid;
        }
    }

    /* Untrusted point QD Cholesky */
    bool cholOk = true;
    for (uint32_t i = 0u; i < n && cholOk; ++i) {
        for (uint32_t j = 0u; j < i; ++j) {
            C11QD s = Lh[(size_t)i * n + j];
            for (uint32_t k = 0u; k < j; ++k) s = cqd_sub(s, cqd_mul(Lh[(size_t)i * n + k], Lh[(size_t)j * n + k]));
            if (Lh[(size_t)j * n + j].c[0] <= 0.0) { cholOk = false; break; }
            Lh[(size_t)i * n + j] = cqd_div(s, Lh[(size_t)j * n + j]);
        }
        if (!cholOk) break;
        C11QD d = Lh[(size_t)i * n + i];
        for (uint32_t k = 0u; k < i; ++k) d = cqd_sub(d, cqd_mul(Lh[(size_t)i * n + k], Lh[(size_t)i * n + k]));
        if (d.c[0] <= 0.0 || !cqd_finite(d)) { cholOk = false; break; }
        Lh[(size_t)i * n + i] = cqd_sqrt(d);
    }
    if (!cholOk) { free(Lh); free(At); free(eq); return false; }

    /* Approximate inverse R ~ Lh^{-1} */
    C11QD* R = (C11QD*)xcalloc(n2, sizeof(C11QD));
    for (uint32_t j = 0u; j < n; ++j) {
        R[(size_t)j * n + j] = cqd_div(cqd_from_d(1.0), Lh[(size_t)j * n + j]);
        for (uint32_t i = j + 1u; i < n; ++i) {
            C11QD s = cqd_zero();
            for (uint32_t k = j; k < i; ++k) s = cqd_add(s, cqd_mul(Lh[(size_t)i * n + k], R[(size_t)k * n + j]));
            R[(size_t)i * n + j] = cqd_div(cqd_neg(s), Lh[(size_t)i * n + i]);
        }
    }

    /* Zero-trust QDI C = R * At * R^T + Gershgorin dominance check */
    C11QDI* T = (C11QDI*)xcalloc(n2, sizeof(C11QDI));
    for (uint32_t i = 0u; i < n; ++i) {
        for (uint32_t j = 0u; j < n; ++j) {
            C11QDI s = cqdi_zero();
            for (uint32_t k = 0u; k <= i; ++k) {
                C11QD rik = R[(size_t)i * n + k];
                if (rik.c[0] != 0.0 || rik.c[1] != 0.0) {
                    s = cqdi_add(s, cqdi_mul(cqdi_pt(rik), At[(size_t)k * n + j]));
                }
            }
            T[(size_t)i * n + j] = s;
        }
    }

    bool ok = true;
    double minG = INFINITY;
    for (uint32_t i = 0u; i < n && ok; ++i) {
        double offHi = 0.0, diagLo = 0.0;
        for (uint32_t j = 0u; j < n; ++j) {
            C11QDI cij = cqdi_zero();
            for (uint32_t k = 0u; k <= j; ++k) {
                C11QD rjk = R[(size_t)j * n + k];
                if (rjk.c[0] != 0.0 || rjk.c[1] != 0.0) {
                    cij = cqdi_add(cij, cqdi_mul(T[(size_t)i * n + k], cqdi_pt(rjk)));
                }
            }
            if (i == j) diagLo = cqdi_lo(cij);
            else offHi = add_up(offHi, cqdi_max_abs(cij));
        }
        double gLo = add_dn(diagLo, -offHi);
        if (!isfinite(gLo) || gLo <= 0.0) ok = false;
        else if (gLo < minG) minG = gLo;
    }

    free(T); free(R); free(Lh); free(At); free(eq);
    if (ok) *minMarginOut = minG;
    return ok;
}

static bool verify_psd_c11(uint32_t n, const C11QDI* A, double* minMarginOut) {
    if (verify_psd_cholesky_c11(n, A, minMarginOut)) return true;
    return verify_psd_rump_c11(n, A, minMarginOut);
}

/* =============================================================================
 * 3. Binary `.csdp1` Reader & Independent Verification Entry Points
 * ============================================================================= */

typedef struct {
    const uint8_t* data;
    size_t size;
    size_t pos;
} Reader;

static bool rd_u32(Reader* r, uint32_t* v) {
    if (r->pos + 4u > r->size) return false;
    memcpy(v, r->data + r->pos, 4u); r->pos += 4u; return true;
}
static bool rd_u16(Reader* r, uint16_t* v) {
    if (r->pos + 2u > r->size) return false;
    memcpy(v, r->data + r->pos, 2u); r->pos += 2u; return true;
}
static bool rd_u64(Reader* r, uint64_t* v) {
    if (r->pos + 8u > r->size) return false;
    memcpy(v, r->data + r->pos, 8u); r->pos += 8u; return true;
}
static bool rd_f64(Reader* r, double* v) {
    if (r->pos + 8u > r->size) return false;
    memcpy(v, r->data + r->pos, 8u); r->pos += 8u; return isfinite(*v);
}
static bool rd_qd(Reader* r, C11QD* q) {
    if (r->pos + 32u > r->size) return false;
    memcpy(q->c, r->data + r->pos, 32u); r->pos += 32u; return cqd_finite(*q);
}
static C11QD* rd_qd_arr(Reader* r, size_t n) {
    C11QD* arr = (C11QD*)xmalloc((n ? n : 1u) * sizeof(C11QD));
    for (size_t i = 0; i < n; ++i) {
        if (!rd_qd(r, &arr[i])) { free(arr); return NULL; }
    }
    return arr;
}

static uint64_t c11_fnv1a64(const uint8_t* data, size_t n) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < n; ++i) {
        h ^= (uint64_t)data[i];
        h *= 1099511628211ULL;
    }
    return h;
}

static uint32_t b3_ld32_csdp(const uint8_t* p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8u) | ((uint32_t)p[2] << 16u) | ((uint32_t)p[3] << 24u);
}
static void b3_st32_csdp(uint8_t* p, uint32_t v) {
    p[0] = (uint8_t)(v & 0xffu); p[1] = (uint8_t)((v >> 8u) & 0xffu);
    p[2] = (uint8_t)((v >> 16u) & 0xffu); p[3] = (uint8_t)((v >> 24u) & 0xffu);
}
static uint32_t b3_rotr_csdp(uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }
static void b3_g_csdp(uint32_t s[16], int a, int b, int c, int d, uint32_t mx, uint32_t my) {
    s[a] = s[a] + s[b] + mx; s[d] = b3_rotr_csdp(s[d] ^ s[a], 16);
    s[c] = s[c] + s[d];      s[b] = b3_rotr_csdp(s[b] ^ s[c], 12);
    s[a] = s[a] + s[b] + my; s[d] = b3_rotr_csdp(s[d] ^ s[a], 8);
    s[c] = s[c] + s[d];      s[b] = b3_rotr_csdp(s[b] ^ s[c], 7);
}
static void b3_compress_csdp(const uint32_t cv[8], const uint8_t blk[64], uint32_t blen,
                             uint64_t ctr, uint32_t flags, uint32_t out[16]) {
    static const uint32_t IV[8] = {
        0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
        0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
    };
    static const uint8_t PERM[16] = {2,6,3,10,7,0,4,13,1,11,12,5,9,14,15,8};
    uint32_t m[16], s[16];
    for (int i = 0; i < 16; ++i) m[i] = b3_ld32_csdp(blk + 4 * i);
    for (int i = 0; i < 8; ++i) s[i] = cv[i];
    s[8] = IV[0]; s[9] = IV[1]; s[10] = IV[2]; s[11] = IV[3];
    s[12] = (uint32_t)ctr; s[13] = (uint32_t)(ctr >> 32u); s[14] = blen; s[15] = flags;
    for (int r = 0; r < 7; ++r) {
        b3_g_csdp(s,0,4,8,12,m[0],m[1]); b3_g_csdp(s,1,5,9,13,m[2],m[3]);
        b3_g_csdp(s,2,6,10,14,m[4],m[5]); b3_g_csdp(s,3,7,11,15,m[6],m[7]);
        b3_g_csdp(s,0,5,10,15,m[8],m[9]); b3_g_csdp(s,1,6,11,12,m[10],m[11]);
        b3_g_csdp(s,2,7,8,13,m[12],m[13]); b3_g_csdp(s,3,4,9,14,m[14],m[15]);
        if (r < 6) { uint32_t t[16]; for (int i = 0; i < 16; ++i) t[i] = m[PERM[i]]; memcpy(m, t, sizeof(m)); }
    }
    for (int i = 0; i < 8; ++i) { s[i] ^= s[i + 8]; s[i + 8] ^= cv[i]; }
    memcpy(out, s, 64u);
}
static uint64_t c11_blake3_64(const uint8_t* data, size_t len) {
    static const uint32_t IV[8] = {
        0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
        0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
    };
    if (len == 0u) {
        uint8_t z[64]; memset(z, 0, 64u);
        uint32_t o[16]; b3_compress_csdp(IV, z, 0u, 0ULL, 11u, o);
        return (uint64_t)o[0] | ((uint64_t)o[1] << 32u);
    }
    uint32_t stack[54][8]; int sp = 0; uint64_t cidx = 0u; size_t pos = 0u;
    while (pos < len) {
        size_t clen = len - pos; if (clen > 1024u) clen = 1024u;
        int only = (cidx == 0u && pos + clen == len);
        uint32_t cv[8]; memcpy(cv, IV, 32u);
        size_t cp = 0u;
        while (cp < clen) {
            size_t bl = clen - cp; if (bl > 64u) bl = 64u;
            uint8_t blk[64]; memset(blk, 0, 64u); memcpy(blk, data + pos + cp, bl);
            uint32_t f = (cp == 0u ? 1u : 0u) | (cp + bl == clen ? 2u : 0u) | ((only && cp + bl == clen) ? 8u : 0u);
            uint32_t o[16]; b3_compress_csdp(cv, blk, (uint32_t)bl, cidx, f, o);
            memcpy(cv, o, 32u); cp += bl;
        }
        if (only) return (uint64_t)cv[0] | ((uint64_t)cv[1] << 32u);
        cidx++;
        uint64_t total = cidx;
        if (pos + clen < len) {
            while ((total & 1ULL) == 0u) {
                uint8_t pblk[64];
                for (int i = 0; i < 8; ++i) b3_st32_csdp(pblk + 4 * i, stack[sp - 1][i]);
                for (int i = 0; i < 8; ++i) b3_st32_csdp(pblk + 32 + 4 * i, cv[i]);
                sp--; uint32_t o[16]; b3_compress_csdp(IV, pblk, 64u, 0ULL, 4u, o);
                memcpy(cv, o, 32u); total >>= 1u;
            }
            memcpy(stack[sp++], cv, 32u);
        } else {
            while (sp > 0) {
                uint8_t pblk[64];
                for (int i = 0; i < 8; ++i) b3_st32_csdp(pblk + 4 * i, stack[sp - 1][i]);
                for (int i = 0; i < 8; ++i) b3_st32_csdp(pblk + 32 + 4 * i, cv[i]);
                sp--; uint32_t o[16]; b3_compress_csdp(IV, pblk, 64u, 0ULL, 4u | (sp == 0 ? 8u : 0u), o);
                memcpy(cv, o, 32u);
            }
            return (uint64_t)cv[0] | ((uint64_t)cv[1] << 32u);
        }
        pos += clen;
    }
    return 0u;
}

static int verify_csdp1_buffer(const uint8_t* buf, size_t sz, bool tamperDiagonal, double* boundOut) {
    double t0 = now_us();
    if (sz < 56u || memcmp(buf, "CSDP1\0\0\0", 8u) != 0) {
        fprintf(stderr, "FAIL: invalid CSDP1 magic or truncated file\n");
        return 1;
    }
    Reader r = {buf, sz, 8u};
    uint32_t ver = 0, mode = 0, flags = 0, rsv = 0;
    uint64_t payloadBytes = 0, storedHash = 0;
    double claimedBound = 0.0, auxParam = 0.0;
    if (!rd_u32(&r, &ver) || !rd_u32(&r, &mode) || !rd_u32(&r, &flags) || !rd_u32(&r, &rsv) ||
        !rd_u64(&r, &payloadBytes) || !rd_u64(&r, &storedHash) || !rd_f64(&r, &claimedBound) || !rd_f64(&r, &auxParam)) {
        fprintf(stderr, "FAIL: corrupt CSDP1 header\n");
        return 1;
    }
    if (ver != 1u || (flags & ~1u) != 0u || rsv != 0u || r.pos + (size_t)payloadBytes != sz) {
        fprintf(stderr, "FAIL: version/flags/payload size mismatch\n");
        return 1;
    }
    {
        uint64_t calcHash = ((flags & 1u) != 0u)
            ? c11_blake3_64(buf + r.pos, (size_t)payloadBytes)
            : c11_fnv1a64(buf + r.pos, (size_t)payloadBytes);
        if (calcHash != storedHash) {
            fprintf(stderr, "FAIL: %s checksum mismatch\n", ((flags & 1u) != 0u) ? "BLAKE3-64" : "FNV-1a64");
            return 1;
        }
    }

    if (mode == 1u) {
        /* Mode 1: 3D Conformal Bootstrap Exclusion */
        uint32_t lambda = 0, nFunc = 0, nFree = 0, nBlocks = 0;
        if (!rd_u32(&r, &lambda) || !rd_u32(&r, &nFunc) || !rd_u32(&r, &nFree) || !rd_u32(&r, &nBlocks)) return 1;
        C11QD* alpha = rd_qd_arr(&r, nFunc);
        C11QD* vId = rd_qd_arr(&r, nFunc);
        C11QD* yFree = rd_qd_arr(&r, nFree);
        if (!alpha || !vId || !yFree) { free(alpha); free(vId); free(yFree); return 1; }

        C11QDI idDot = cqdi_zero();
        for (uint32_t k = 0; k < nFunc; ++k) idDot = cqdi_add(idDot, cqdi_mul(cqdi_pt(alpha[k]), cqdi_pt(vId[k])));
        double idLo = cqdi_lo(idDot);
        if (!(isfinite(idLo) && idLo > 0.0)) {
            fprintf(stderr, "FAIL: alpha . V_id outward lower bound %.3e <= 0\n", idLo);
            free(alpha); free(vId); free(yFree);
            return 1;
        }

        double minGram = INFINITY, maxResid = 0.0;
        bool ok = true;
        for (uint32_t j = 0; j < nBlocks && ok; ++j) {
            uint32_t rb = 0, deg = 0, iso = 0, d0 = 0, d1 = 0, hasOdd = 0;
            if (!rd_u32(&r, &rb) || !rd_u32(&r, &deg) || !rd_u32(&r, &iso) ||
                !rd_u32(&r, &d0) || !rd_u32(&r, &d1) || !rd_u32(&r, &hasOdd)) { ok = false; break; }
            uint32_t nSample = iso ? 1u : (deg + 1u);
            uint32_t svecDim = rb * (rb + 1u) / 2u;
            uint32_t nEq = nSample * svecDim;
            uint32_t m0 = d0 + 1u, p0 = rb * m0;
            uint32_t m1 = hasOdd ? (d1 + 1u) : 0u, p1 = hasOdd ? (rb * m1) : 0u;

            C11QD* sPts = rd_qd_arr(&r, nSample);
            C11QD* q0 = rd_qd_arr(&r, (size_t)nSample * m0);
            C11QD* q1 = hasOdd ? rd_qd_arr(&r, (size_t)nSample * m1) : NULL;
            C11QD* m0v = rd_qd_arr(&r, nEq);
            C11QD* mVar = rd_qd_arr(&r, (size_t)nEq * nFree);
            C11QD* Y0 = rd_qd_arr(&r, (size_t)p0 * p0);
            C11QD* Y1 = hasOdd ? rd_qd_arr(&r, (size_t)p1 * p1) : NULL;

            if (!sPts || !q0 || (hasOdd && !q1) || !m0v || !mVar || !Y0 || (hasOdd && !Y1)) {
                ok = false;
            } else {
                if (tamperDiagonal && j == 0u) Y0[0] = cqd_from_d(-1.0);

                C11QDI* Y0i = (C11QDI*)xmalloc((size_t)p0 * p0 * sizeof(C11QDI));
                for (uint32_t a = 0; a < p0; ++a)
                    for (uint32_t b = 0; b <= a; ++b) {
                        C11QD avg = cqd_ldexp(cqd_add(Y0[a * p0 + b], Y0[b * p0 + a]), -1);
                        Y0i[a * p0 + b] = Y0i[b * p0 + a] = cqdi_pt(avg);
                    }
                double m0Lo = -1.0;
                if (!verify_psd_c11(p0, Y0i, &m0Lo)) {
                    fprintf(stderr, "FAIL: block %u Y0 failed C11 outward PSD\n", j);
                    ok = false;
                }
                if (m0Lo < minGram) minGram = m0Lo;

                C11QDI* Y1i = NULL;
                if (ok && hasOdd) {
                    Y1i = (C11QDI*)xmalloc((size_t)p1 * p1 * sizeof(C11QDI));
                    for (uint32_t a = 0; a < p1; ++a)
                        for (uint32_t b = 0; b <= a; ++b) {
                            C11QD avg = cqd_ldexp(cqd_add(Y1[a * p1 + b], Y1[b * p1 + a]), -1);
                            Y1i[a * p1 + b] = Y1i[b * p1 + a] = cqdi_pt(avg);
                        }
                    double m1Lo = -1.0;
                    if (!verify_psd_c11(p1, Y1i, &m1Lo)) {
                        fprintf(stderr, "FAIL: block %u Y1 failed C11 outward PSD\n", j);
                        ok = false;
                    }
                    if (m1Lo < minGram) minGram = m1Lo;
                }

                /* Polynomial sample-point identity check */
                for (uint32_t k = 0; k < nSample && ok; ++k) {
                    C11QDI xk = cqdi_pt(sPts[k]);
                    for (uint32_t r1 = 0; r1 < rb; ++r1) {
                        for (uint32_t r2 = 0; r2 <= r1; ++r2) {
                            uint32_t eqIdx = k * svecDim + (r1 * (r1 + 1u) / 2u + r2);
                            C11QDI lhs = cqdi_pt(m0v[eqIdx]);
                            size_t rowOff = (size_t)eqIdx * nFree;
                            for (uint32_t n = 0; n < nFree; ++n) {
                                lhs = cqdi_sub(lhs, cqdi_mul(cqdi_pt(mVar[rowOff + n]), cqdi_pt(yFree[n])));
                            }
                            C11QDI rhs = cqdi_zero();
                            for (uint32_t a = 0; a < m0; ++a) {
                                C11QDI qa = cqdi_pt(q0[(size_t)k * m0 + a]);
                                for (uint32_t b = 0; b < m0; ++b) {
                                    C11QDI qb = cqdi_pt(q0[(size_t)k * m0 + b]);
                                    rhs = cqdi_add(rhs, cqdi_mul(cqdi_mul(qa, qb), Y0i[(r1 * m0 + a) * p0 + (r2 * m0 + b)]));
                                }
                            }
                            if (hasOdd) {
                                C11QDI odd = cqdi_zero();
                                for (uint32_t a = 0; a < m1; ++a) {
                                    C11QDI qa = cqdi_pt(q1[(size_t)k * m1 + a]);
                                    for (uint32_t b = 0; b < m1; ++b) {
                                        C11QDI qb = cqdi_pt(q1[(size_t)k * m1 + b]);
                                        odd = cqdi_add(odd, cqdi_mul(cqdi_mul(qa, qb), Y1i[(r1 * m1 + a) * p1 + (r2 * m1 + b)]));
                                    }
                                }
                                rhs = cqdi_add(rhs, cqdi_mul(xk, odd));
                            }
                            double errHi = cqdi_max_abs(cqdi_sub(lhs, rhs));
                            if (errHi > maxResid) maxResid = errHi;
                        }
                    }
                }
                free(Y0i);
                free(Y1i);
            }
            free(sPts); free(q0); free(q1); free(m0v); free(mVar); free(Y0); free(Y1);
        }

        free(alpha); free(vId); free(yFree);
        if (!ok || !(isfinite(maxResid) && maxResid < 1e-14 && maxResid < minGram * 1e-10)) {
            fprintf(stderr, "FAIL: CFT bootstrap proof failed (maxResid=%.3e, minGram=%.3e)\n", maxResid, minGram);
            return 1;
        }
        printf("PASS [C11 CSDP1-CFT]: Lambda=%u (dS=%.6f, dE=%.6f) CERTIFIED EXCLUDED | idLo=%.12f minGram=%.3e maxResid=%.3e time=%.1f us\n",
               lambda, auxParam, claimedBound, idLo, minGram, maxResid, now_us() - t0);
        return 0;
    }

    if (mode == 2u) {
        /* Mode 2: Certified 2-RDM Quantum Many-Body Ground-State Lower Bound */
        uint32_t numEq = 0, nBlocks = 0, M = 0, nElec = 0;
        C11QD eNuc;
        if (!rd_u32(&r, &numEq) || !rd_u32(&r, &nBlocks) || !rd_u32(&r, &M) || !rd_u32(&r, &nElec) || !rd_qd(&r, &eNuc)) return 1;
        C11QD* b = rd_qd_arr(&r, numEq);
        C11QD* y = rd_qd_arr(&r, numEq);
        if (!b || !y) { free(b); free(y); return 1; }

        C11QDI eLb = cqdi_pt(eNuc);
        for (uint32_t a = 0; a < numEq; ++a) eLb = cqdi_add(eLb, cqdi_mul(cqdi_pt(b[a]), cqdi_pt(y[a])));

        double minMargin = INFINITY;
        bool ok = true;
        for (uint32_t j = 0; j < nBlocks && ok; ++j) {
            uint32_t ord = 0, nTrip = 0;
            C11QD trBound, shift;
            if (!rd_u32(&r, &ord) || !rd_u32(&r, &nTrip) || !rd_qd(&r, &trBound) || !rd_qd(&r, &shift)) {
                ok = false; break;
            }
            if (shift.c[0] < 0.0) { fprintf(stderr, "FAIL: negative shift delta\n"); ok = false; break; }
            C11QD* C = rd_qd_arr(&r, (size_t)ord * ord);
            uint32_t* eqOff = (uint32_t*)xmalloc((size_t)(numEq + 1u) * sizeof(uint32_t));
            bool hdrOk = (C != NULL);
            for (uint32_t a = 0; a <= numEq && hdrOk; ++a) if (!rd_u32(&r, &eqOff[a])) hdrOk = false;

            C11QDI* Sqdi = NULL;
            if (hdrOk) {
                Sqdi = (C11QDI*)xmalloc((size_t)ord * ord * sizeof(C11QDI));
                for (size_t k = 0; k < (size_t)ord * ord; ++k) Sqdi[k] = cqdi_pt(C[k]);
                for (uint32_t i = 0; i < ord; ++i) {
                    Sqdi[(size_t)i * ord + i] = cqdi_add(Sqdi[(size_t)i * ord + i], cqdi_pt(shift));
                }
                if (tamperDiagonal && j == 0u) Sqdi[0] = cqdi_pt(cqd_from_d(-10.0));

                uint32_t curEq = 0u;
                for (uint32_t t = 0; t < nTrip && hdrOk; ++t) {
                    while (curEq < numEq && t >= eqOff[curEq + 1u]) ++curEq;
                    uint16_t row = 0, col = 0;
                    uint32_t pad = 0;
                    C11QD val;
                    if (!rd_u16(&r, &row) || !rd_u16(&r, &col) || !rd_u32(&r, &pad) || !rd_qd(&r, &val)) {
                        hdrOk = false; break;
                    }
                    if (row >= ord || col >= ord || curEq >= numEq) { hdrOk = false; break; }
                    C11QDI pr = cqdi_mul(cqdi_pt(y[curEq]), cqdi_pt(val));
                    size_t i1 = (size_t)row * ord + col;
                    Sqdi[i1] = cqdi_sub(Sqdi[i1], pr);
                    if (row != col) {
                        size_t i2 = (size_t)col * ord + row;
                        Sqdi[i2] = cqdi_sub(Sqdi[i2], pr);
                    }
                }
            }
            if (!hdrOk) {
                ok = false;
            } else {
                double mLo = -1.0;
                if (!verify_psd_c11(ord, Sqdi, &mLo)) {
                    fprintf(stderr, "FAIL: 2-RDM block %u (order=%u) failed C11 outward PSD\n", j, ord);
                    ok = false;
                }
                if (mLo < minMargin) minMargin = mLo;
                eLb = cqdi_sub(eLb, cqdi_mul(cqdi_pt(shift), cqdi_pt(trBound)));
            }
            free(Sqdi); free(eqOff); free(C);
        }

        free(b); free(y);
        double verifiedLo = cqdi_lo(eLb);
        if (!ok) return 1;
        if (!isfinite(verifiedLo) || !isfinite(claimedBound) || claimedBound > verifiedLo) {
            fprintf(stderr, "FAIL: Mode-2 lower bound (verifiedLo=%a claimed=%a)\n", verifiedLo, claimedBound);
            return 1;
        }
        if (boundOut) *boundOut = verifiedLo;
        printf("PASS [C11 CSDP1-2RDM]: M=%u N=%u verifiedLo=%a claimed=%a (aux=%a, minMargin=%a, time=%.1f us)\n",
               M, nElec, verifiedLo, claimedBound, auxParam, minMargin, now_us() - t0);
        return 0;
    }

    fprintf(stderr, "FAIL: unknown CSDP1 mode %u\n", mode);
    return 1;
}

#ifndef CSDP1_C11_NO_MAIN
/* The v1 header contains magic[8], four u32 fields and two u64 fields before
 * claimedBound. The checksum covers the payload, which this test leaves intact. */
static bool test_mode2_claims(uint8_t* buf, size_t sz, double verifiedLo) {
    const size_t claimPos = 8u + 4u * sizeof(uint32_t) + 2u * sizeof(uint64_t);
    if (!isfinite(verifiedLo) || claimPos + sizeof(double) > sz) return false;
    double values[] = {verifiedLo, nextafter(verifiedLo, -INFINITY), nextafter(verifiedLo, INFINITY),
                       NAN, INFINITY, -INFINITY};
    uint8_t saved[sizeof(double)];
    memcpy(saved, buf + claimPos, sizeof(saved));
    bool ok = true;
    for (size_t i = 0u; i < sizeof(values) / sizeof(values[0]); ++i) {
        bool expect = i == 0u || (i == 1u && isfinite(values[i]));
        memcpy(buf + claimPos, &values[i], sizeof(values[i]));
        bool accepted = verify_csdp1_buffer(buf, sz, false, NULL) == 0;
        if (accepted != expect) ok = false;
    }
    memcpy(buf + claimPos, saved, sizeof(saved));
    return ok;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <proof.csdp1> [--tamper-test] [--claim-test]\n", argv[0]);
        return 2;
    }
    const char* path = argv[1];
    bool runTamper = false, runClaim = false;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--tamper-test") == 0) runTamper = true;
        else if (strcmp(argv[i], "--claim-test") == 0) runClaim = true;
        else { fprintf(stderr, "Unknown option: %s\n", argv[i]); return 2; }
    }

    FILE* fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "FAIL: cannot open %s\n", path); return 2; }
    fseek(fp, 0, SEEK_END);
    long fsz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    if (fsz <= 0) { fclose(fp); fprintf(stderr, "FAIL: empty file\n"); return 2; }
    uint8_t* buf = (uint8_t*)xmalloc((size_t)fsz);
    if (fread(buf, 1u, (size_t)fsz, fp) != (size_t)fsz) {
        fclose(fp); free(buf); fprintf(stderr, "FAIL: short read\n"); return 2;
    }
    fclose(fp);

    double verifiedLo = NAN;
    int rc = verify_csdp1_buffer(buf, (size_t)fsz, false, &verifiedLo);
    if (rc == 0 && runClaim) {
        if (!test_mode2_claims(buf, (size_t)fsz, verifiedLo)) {
            fprintf(stderr, "FAIL: Mode-2 header claim boundary test\n");
            free(buf);
            return 1;
        }
        printf("PASS [C11 CLAIM-TEST]: equality, adjacent binary64 claims and nonfinite claims checked\n");
    }
    if (rc == 0 && runTamper) {
        int trc = verify_csdp1_buffer(buf, (size_t)fsz, true, NULL);
        if (trc == 0) {
            fprintf(stderr, "FAIL: negative tamper test was NOT rejected!\n");
            free(buf);
            return 1;
        }
        printf("PASS [C11 TAMPER-TEST]: perturbed diagonal entry cleanly REJECTED\n");
    }
    free(buf);
    return rc;
}
#endif /* CSDP1_C11_NO_MAIN */

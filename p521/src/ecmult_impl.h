/***********************************************************************
 * Copyright (c) 2013, 2014, 2017 Pieter Wuille, Andrew Poelstra       *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef P521_ECMULT_IMPL_H
#define P521_ECMULT_IMPL_H

#include <string.h>

#include "group.h"
#include "scalar.h"
#include "ecmult.h"
#include "precomputed_ecmult.h"
#include "util.h"

#ifdef EXHAUSTIVE_TEST_ORDER
#  if EXHAUSTIVE_TEST_ORDER == 61
#    define WINDOW_A 5
#  elif EXHAUSTIVE_TEST_ORDER == 17
#    define WINDOW_A 4
#  else
#    define WINDOW_A 3
#  endif
#else
#  ifndef P521_WINDOW_A
#    define P521_WINDOW_A 6
#  endif
#  if P521_WINDOW_A < 2 || P521_WINDOW_A > 6
#    error "P521_WINDOW_A must be between 2 and 6"
#  endif
#  define WINDOW_A P521_WINDOW_A
#endif

#define ECMULT_TABLE_SIZE_A ECMULT_TABLE_SIZE(WINDOW_A)

/* Build odd multiples table [1*a, 3*a, ..., (2*n - 1)*a] with common denominator globalz.
 * Note: For a = -3 curves, doubling only runs once on the real curve; chord additions
 * in the isomorphic curve are independent of curve parameter a. Under EXHAUSTIVE_TEST_ORDER,
 * small group orders can wrap around and hit doubling inside the loop, so we compute directly
 * in true Jacobian coordinates there. */
static void p521_ecmult_odd_multiples_table(int n, p521_ge *pre_a, p521_fe *zr, p521_fe *z, const p521_gej *a) {
    p521_gej d, ai;
    p521_ge d_ge;
    int i;

    VERIFY_CHECK(!a->infinity);

#ifdef EXHAUSTIVE_TEST_ORDER
    {
        p521_gej *pts = (p521_gej *)checked_malloc(&default_error_callback, (size_t)n * sizeof(p521_gej));
        p521_gej_double_var(&d, a, NULL);
        pts[0] = *a;
        for (i = 1; i < n; i++) {
            p521_gej_add_var(&pts[i], &pts[i - 1], &d, NULL);
        }
        p521_ge_set_all_gej_var(pre_a, pts, (size_t)n);
        for (i = 0; i < n; i++) {
            p521_fe_set_int(&zr[i], 1);
        }
        p521_fe_set_int(z, 1);
        free(pts);
        return;
    }
#endif

    p521_gej_double_var(&d, a, NULL);
    p521_ge_set_xy(&d_ge, &d.x, &d.y);
    p521_ge_set_gej_zinv(&pre_a[0], a, &d.z);
    p521_gej_set_ge(&ai, &pre_a[0]);
    ai.z = a->z;
    zr[0] = d.z;

    for (i = 1; i < n; i++) {
        p521_gej_add_ge_var(&ai, &ai, &d_ge, &zr[i]);
        p521_ge_set_xy(&pre_a[i], &ai.x, &ai.y);
    }
    p521_fe_mul(z, &ai.z, &d.z);
}

/* Convert pre_a[0..n-1] from common-Z representation (with globalz) to true affine (Z = 1)
 * given zinv = 1 / globalz. */
static void p521_ecmult_table_apply_zinv(int n, p521_ge *pre_a, const p521_fe *zinv) {
    p521_fe z2, z3;
    int i;
    p521_fe_sqr(&z2, zinv);
    p521_fe_mul(&z3, &z2, zinv);
    for (i = 0; i < n; i++) {
        if (!pre_a[i].infinity) {
            p521_fe_mul(&pre_a[i].x, &pre_a[i].x, &z2);
            p521_fe_mul(&pre_a[i].y, &pre_a[i].y, &z3);
        }
    }
}

SECP256K1_INLINE static void p521_ecmult_table_get_ge(p521_ge *r, const p521_ge *pre, int n, int w) {
    (void)w;
    VERIFY_CHECK((n & 1) == 1);
    VERIFY_CHECK(n >= -((1 << (w - 1)) - 1) && n <= ((1 << (w - 1)) - 1));
    if (n > 0) {
        *r = pre[(n - 1) >> 1];
    } else {
        *r = pre[(-n - 1) >> 1];
        p521_fe_negate(&r->y, &r->y, 1);
    }
}

SECP256K1_INLINE static void p521_ecmult_table_get_ge_storage(p521_ge *r, const p521_ge_storage *pre, int n, int w) {
    (void)w;
    VERIFY_CHECK((n & 1) == 1);
    VERIFY_CHECK(n >= -((1 << (w - 1)) - 1) && n <= ((1 << (w - 1)) - 1));
    if (n > 0) {
        p521_ge_from_storage(r, &pre[(n - 1) >> 1]);
    } else {
        p521_ge_from_storage(r, &pre[(-n - 1) >> 1]);
        p521_fe_negate(&r->y, &r->y, 1);
    }
}

/* Compact signed wNAF digit type for WINDOW_G: int16_t covers 2 <= w <= 16
 * (digits in [-32767, 32767]); wider windows (17 <= w <= 24) widen to int32_t. */
#if WINDOW_G <= 16
typedef int16_t p521_wnaf_g_t;
#define P521_WNAF_G_MAX_W 16
#else
typedef int32_t p521_wnaf_g_t;
#define P521_WNAF_G_MAX_W 24
#endif

/* Convert a scalar a into width-w signed wNAF of length <= len (variable time).
 * If a >= n/2 (is_high), negates a first for full-width scalars (len >= 522);
 * for half-width scalars (a < 2^261, len <= 265), keeps sign = +1 directly. */
#define P521_DEFINE_ECMULT_WNAF(fn_name, elem_t, max_w) \
static int fn_name(elem_t *wnaf, int len, const p521_scalar *a, int w) { \
    p521_scalar s = *a; \
    int last_set_bit = -1; \
    int bit = 0; \
    int sign = 1; \
    int carry = 0; \
    VERIFY_CHECK(wnaf != NULL); \
    VERIFY_CHECK(0 <= len && len <= P521_WNAF_LEN); \
    VERIFY_CHECK(a != NULL); \
    VERIFY_CHECK(2 <= w && w <= (max_w)); \
    memset(wnaf, 0, (size_t)len * sizeof(elem_t)); \
    if (len >= P521_WNAF_LEN && p521_scalar_is_high(&s)) { \
        p521_scalar_negate(&s, &s); \
        sign = -1; \
    } \
    while (bit < len) { \
        int now, word; \
        if (p521_scalar_get_bits_var(&s, (unsigned int)bit, 1) == (unsigned int)carry) { \
            bit++; \
            continue; \
        } \
        now = w; \
        if (now > len - bit) { \
            now = len - bit; \
        } \
        word = (int)p521_scalar_get_bits_var(&s, (unsigned int)bit, (unsigned int)now) + carry; \
        carry = (word >> (w - 1)) & 1; \
        word -= carry << w; \
        wnaf[bit] = (elem_t)(sign * word); \
        last_set_bit = bit; \
        bit += now; \
    } \
    VERIFY_CHECK(carry == 0); \
    return last_set_bit + 1; \
}

/* Compact 8-bit signed wNAF for WINDOW_A (2 <= w <= 6, digits in [-31, 31]). */
P521_DEFINE_ECMULT_WNAF(p521_ecmult_wnaf_i8, signed char, 6)
/* Compact signed wNAF for WINDOW_G (int16_t for w <= 16, int32_t for 17..24). */
P521_DEFINE_ECMULT_WNAF(p521_ecmult_wnaf_g, p521_wnaf_g_t, P521_WNAF_G_MAX_W)

static int p521_coz_odd_multiples_build(int n, p521_ge *xy_out, p521_fe *h_chain,
                                        p521_fe *z_final, const p521_ge *p);
static int p521_coz_odd_multiples_globalz(int n, p521_ge *pre_a, p521_fe *h_chain,
                                          p521_fe *z_final, const p521_ge *p);
static void p521_coz_odd_multiples_finish(int n, p521_ge *aff_out, const p521_ge *coz_xy,
                                          const p521_fe *h_chain, const p521_fe *z_inv_final,
                                          const p521_ge *orig_p);

static void p521_ecmult(p521_gej *r, const p521_gej *a, const p521_scalar *na, const p521_scalar *ng) {
    signed char wnaf_na[P521_WNAF_LEN];
    int bits_na = 0;
    /* Shared generator wNAF buffer: holds either two 265-entry split-G halves or one 522-entry full-G wNAF. */
    p521_wnaf_g_t wnaf_ng_buf[2 * P521_WNAF_HALF_LEN];
    p521_wnaf_g_t *wnaf_ng0 = wnaf_ng_buf;
    p521_wnaf_g_t *wnaf_ng1 = wnaf_ng_buf + P521_WNAF_HALF_LEN;
    p521_wnaf_g_t *wnaf_ng = wnaf_ng_buf;
    int bits_ng0 = 0, bits_ng1 = 0, bits_ng = 0;
    int use_split_g = 0;
    int bits = 0, i;
    p521_ge pre_a[ECMULT_TABLE_SIZE_A];
    p521_fe zr[ECMULT_TABLE_SIZE_A];
    p521_fe globalz, globalz_sq;
    const p521_fe *z_sq_ptr = NULL;
    p521_ge tmpa;
    int wg = WINDOW_G;

    STATIC_ASSERT(2 * P521_WNAF_HALF_LEN >= P521_WNAF_LEN);
    STATIC_ASSERT(WINDOW_A >= 2 && WINDOW_A <= 6);
    STATIC_ASSERT(WINDOW_G >= 2 && WINDOW_G <= P521_WNAF_G_MAX_W);

#ifdef EXHAUSTIVE_TEST_ORDER
#  if EXHAUSTIVE_TEST_ORDER == 61
    wg = 5;
#  elif EXHAUSTIVE_TEST_ORDER == 17
    wg = 4;
#  else
    wg = 3;
#  endif
#endif

    if (na != NULL && !p521_scalar_is_zero(na) && a != NULL && !a->infinity) {
        int coz_ok = 0;
        bits_na = p521_ecmult_wnaf_i8(wnaf_na, P521_WNAF_LEN, na, WINDOW_A);
        if (bits_na > bits) bits = bits_na;
        /* Fast in-place Co-Z table build (4M+2S/entry) with zero field inversion
         * when input point is affine (Z == 1). */
        if (p521_fe_equal(&a->z, &p521_fe_one)) {
            p521_ge age;
            p521_ge_set_xy(&age, &a->x, &a->y);
            coz_ok = p521_coz_odd_multiples_globalz(ECMULT_TABLE_SIZE_A, pre_a, zr, &globalz, &age);
        }
        if (!coz_ok) {
            p521_ecmult_odd_multiples_table(ECMULT_TABLE_SIZE_A, pre_a, zr, &globalz, a);
            p521_ge_table_set_globalz(ECMULT_TABLE_SIZE_A, pre_a, zr);
        }
        p521_fe_sqr(&globalz_sq, &globalz);
        z_sq_ptr = &globalz_sq;
    }

    if (ng != NULL && !p521_scalar_is_zero(ng)) {
#ifndef EXHAUSTIVE_TEST_ORDER
        if (bits_na == 0) {
            /* Generator-only multiply: split into 261-bit halves -> <= 262 doublings! */
            p521_scalar w0, w1;
            p521_scalar_split_g(&w0, &w1, ng);
            bits_ng0 = p521_ecmult_wnaf_g(wnaf_ng0, P521_WNAF_HALF_LEN, &w0, wg);
            bits_ng1 = p521_ecmult_wnaf_g(wnaf_ng1, P521_WNAF_HALF_LEN, &w1, wg);
            if (bits_ng0 > bits) bits = bits_ng0;
            if (bits_ng1 > bits) bits = bits_ng1;
            use_split_g = 1;
        } else
#endif
        {
            bits_ng = p521_ecmult_wnaf_g(wnaf_ng, P521_WNAF_LEN, ng, wg);
            if (bits_ng > bits) bits = bits_ng;
        }
    }

    {
        int pending_dbl = 0;
        p521_gej_set_infinity(r);
        for (i = bits - 1; i >= 0; i--) {
            int n_a = (i < bits_na) ? wnaf_na[i] : 0;
            int n_g0 = (use_split_g && i < bits_ng0) ? wnaf_ng0[i] : 0;
            int n_g1 = (use_split_g && i < bits_ng1) ? wnaf_ng1[i] : 0;
            int n_g = (!use_split_g && i < bits_ng) ? wnaf_ng[i] : 0;
            pending_dbl++;
            if (n_a || n_g0 || n_g1 || n_g) {
                if (!r->infinity) {
                    if (pending_dbl >= 3) {
                        p521_gej_tangent_double_n_var(r, pending_dbl, z_sq_ptr);
                    } else {
                        while (pending_dbl > 0) {
                            p521_gej_double_z_var(r, r, z_sq_ptr);
                            pending_dbl--;
                        }
                    }
                }
                pending_dbl = 0;
                if (n_a) {
                    p521_ecmult_table_get_ge(&tmpa, pre_a, n_a, WINDOW_A);
                    p521_gej_add_ge_z_var(r, r, &tmpa, z_sq_ptr);
                }
                if (n_g0) {
                    p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g, n_g0, wg);
                    p521_gej_add_ge_var(r, r, &tmpa, NULL);
                }
                if (n_g1) {
                    p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g_261, n_g1, wg);
                    p521_gej_add_ge_var(r, r, &tmpa, NULL);
                }
                if (n_g) {
                    p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g, n_g, wg);
                    if (z_sq_ptr != NULL) {
                        p521_gej_add_zinv_z_var(r, r, &tmpa, &globalz, z_sq_ptr);
                    } else {
                        p521_gej_add_ge_var(r, r, &tmpa, NULL);
                    }
                }
            }
        }
        if (!r->infinity && pending_dbl > 0) {
            if (pending_dbl >= 3) {
                p521_gej_tangent_double_n_var(r, pending_dbl, z_sq_ptr);
            } else {
                while (pending_dbl > 0) {
                    p521_gej_double_z_var(r, r, z_sq_ptr);
                    pending_dbl--;
                }
            }
        }
        if (z_sq_ptr != NULL && !r->infinity) {
            p521_fe_mul(&r->z, &r->z, &globalz);
        }
    }
}

/* Affine Co-Z doubling-with-update for a = -3 (3M + 3S):
 * Given affine p1 = (x, y, 1), computes dbl_xy = 2*p1 and p1_xy = p1 sharing
 * common Z = z_out = 2*y. All output coordinates have magnitude 1. */
static void p521_coz_dblu_ge(p521_ge *dbl_xy, p521_ge *p1_xy, p521_fe *z_out, const p521_ge *p1) {
    p521_fe x = p1->x, y = p1->y;
    p521_fe gamma, beta, alpha, t1, t2, x3, y3, x1p, y1p;

    p521_fe_normalize_weak(&x);
    p521_fe_normalize_weak(&y);
    p521_fe_sqr(&gamma, &y);
    p521_fe_mul(&beta, &x, &gamma);
    p521_fe_sub(&t1, &x, &p521_fe_one, 1);
    t2 = x;
    p521_fe_add_int(&t2, 1);
    p521_fe_mul(&alpha, &t1, &t2);
    p521_fe_mul_int(&alpha, 3);
    p521_fe_sqr(&x3, &alpha);
    t2 = beta;
    p521_fe_mul_int(&t2, 8);
    p521_fe_sub(&x3, &x3, &t2, 8);
    p521_fe_normalize_weak(&x3);
    *z_out = y;
    p521_fe_mul_int(z_out, 2);
    p521_fe_normalize_weak(z_out);
    x1p = beta;
    p521_fe_mul_int(&x1p, 4);
    p521_fe_normalize_weak(&x1p);
    p521_fe_sub(&t1, &x1p, &x3, 1);
    p521_fe_mul(&y3, &alpha, &t1);
    p521_fe_sqr(&y1p, &gamma);
    p521_fe_mul_int(&y1p, 8);
    p521_fe_normalize_weak(&y1p);
    p521_fe_sub(&y3, &y3, &y1p, 1);
    p521_fe_normalize_weak(&y3);

    p521_ge_set_xy(dbl_xy, &x3, &y3);
    p521_ge_set_xy(p1_xy, &x1p, &y1p);
}

/* Meloni Co-Z addition-with-update (ZADDU, 4M + 2S, curve-a independent):
 * Given p1, p2 sharing Z (magnitude 1), computes sum_xy = p1 + p2 and
 * p1_upd = p1 at new common Z' = Z * h_out. Safe for p1_upd == p1.
 * Returns 0 if p1.X == p2.X (degenerate collision). */
static int p521_coz_zaddu(p521_ge *sum_xy, p521_ge *p1_upd, p521_fe *h_out,
                          const p521_ge *p1, const p521_ge *p2) {
    p521_fe h, a_fe, b_fe, c_fe, d_fe, t1, t2, x3, y3, y1p;

    p521_fe_sub(&h, &p2->x, &p1->x, 1);
    if (EXPECT(p521_fe_normalizes_to_zero_var(&h), 0)) {
        return 0;
    }
    p521_fe_normalize_weak(&h);
    p521_fe_sqr(&a_fe, &h);
    p521_fe_mul(&b_fe, &p1->x, &a_fe);
    p521_fe_mul(&c_fe, &p2->x, &a_fe);
    p521_fe_sub(&t1, &p2->y, &p1->y, 1);
    p521_fe_sqr(&d_fe, &t1);
    t2 = b_fe;
    p521_fe_add(&t2, &c_fe);
    p521_fe_sub(&x3, &d_fe, &t2, 2);
    p521_fe_normalize_weak(&x3);
    p521_fe_sub(&t2, &c_fe, &b_fe, 1);
    p521_fe_mul(&y1p, &p1->y, &t2);
    p521_fe_sub(&t2, &b_fe, &x3, 1);
    p521_fe_mul(&y3, &t1, &t2);
    p521_fe_sub(&y3, &y3, &y1p, 1);
    p521_fe_normalize_weak(&y3);

    p521_ge_set_xy(sum_xy, &x3, &y3);
    p521_ge_set_xy(p1_upd, &b_fe, &y1p);
    *h_out = h;
    return 1;
}

/* Build odd multiples [1*P, 3*P, ..., (2*n - 1)*P] in Co-Z form using
 * 3M+3S initial DBLU + (n-1)*(5M+2S) ZADDU steps. Returns 1 on success,
 * 0 if degenerate collision occurs (only possible on tiny exhaustive curves). */
static int p521_coz_odd_multiples_build(int n, p521_ge *xy_out, p521_fe *h_chain,
                                        p521_fe *z_final, const p521_ge *p) {
    p521_ge d_xy;
    p521_fe z_acc;
    int j;

    VERIFY_CHECK(!p->infinity);
    p521_coz_dblu_ge(&d_xy, &xy_out[0], &z_acc, p);
    if (EXPECT(p521_fe_normalizes_to_zero_var(&z_acc), 0)) {
        return 0;
    }
    for (j = 1; j < n; j++) {
        if (!p521_coz_zaddu(&xy_out[j], &d_xy, &h_chain[j], &d_xy, &xy_out[j - 1])) {
            return 0;
        }
        p521_fe_mul(&z_acc, &z_acc, &h_chain[j]);
    }
    *z_final = z_acc;
    return 1;
}

/* Build odd multiples [1*P, 3*P, ..., (2*n - 1)*P] in common-Z form with zero
 * field inversions: 3M+3S initial DBLU + (n-1)*(4M+2S) ZADDU + backward rescale
 * to common Z = z_final. Every entry satisfies (x/z_final^2, y/z_final^3) = (2j+1)*P.
 * Returns 1 on success, 0 on degenerate collision (tiny exhaustive curves). */
static int p521_coz_odd_multiples_globalz(int n, p521_ge *pre_a, p521_fe *h_chain,
                                          p521_fe *z_final, const p521_ge *p) {
    p521_ge d_xy;
    p521_fe z0, zs;
    int j;

    VERIFY_CHECK(!p->infinity && n >= 1);
    p521_coz_dblu_ge(&d_xy, &pre_a[0], &z0, p);
    if (EXPECT(p521_fe_normalizes_to_zero_var(&z0), 0)) {
        return 0;
    }
    for (j = 1; j < n; j++) {
        if (!p521_coz_zaddu(&pre_a[j], &d_xy, &h_chain[j], &d_xy, &pre_a[j - 1])) {
            return 0;
        }
    }
    p521_fe_normalize_weak(&pre_a[n - 1].y);
    if (n == 1) {
        *z_final = z0;
        return 1;
    }
    zs = h_chain[n - 1];
    for (j = n - 2; j >= 0; j--) {
        if (j != n - 2) {
            p521_fe_mul(&zs, &zs, &h_chain[j + 1]);
        }
        p521_ge_set_ge_zinv(&pre_a[j], &pre_a[j], &zs);
    }
    p521_fe_mul(z_final, &z0, &zs);
    return 1;
}

/* Unwind z_final_inv through h_chain to convert all Co-Z entries to true affine
 * coordinates (Z = 1). Entry 0 copies orig_p directly (saving 3M+1S). */
static void p521_coz_odd_multiples_finish(int n, p521_ge *aff_out, const p521_ge *xy_in,
                                          const p521_fe *h_chain, const p521_fe *z_final_inv,
                                          const p521_ge *orig_p) {
    p521_fe zi = *z_final_inv;
    int j;
    for (j = n - 1; j >= 1; j--) {
        p521_fe zi2, zi3;
        p521_fe_sqr(&zi2, &zi);
        p521_fe_mul(&zi3, &zi2, &zi);
        p521_fe_mul(&aff_out[j].x, &xy_in[j].x, &zi2);
        p521_fe_mul(&aff_out[j].y, &xy_in[j].y, &zi3);
        aff_out[j].infinity = 0;
        if (j > 1) {
            p521_fe_mul(&zi, &zi, &h_chain[j]);
        }
    }
    aff_out[0] = *orig_p;
    p521_fe_normalize_weak(&aff_out[0].x);
    p521_fe_normalize_weak(&aff_out[0].y);
}

#if WINDOW_A < 5
#  define SHORT_WINDOW_A WINDOW_A
#else
#  define SHORT_WINDOW_A 5
#endif
#define SHORT_TABLE_SIZE_A ECMULT_TABLE_SIZE(SHORT_WINDOW_A)

/* Fast single-table double multiply for 256-bit scalar na (variable time):
 * Computes r = na * a + ng * G in <= 261 doublings using precomputed
 * (p521_pre_g, p521_pre_g_261) and a single dynamic Co-Z table for affine a
 * kept at common Z = globalz (zero field inversions, zero Half-GCD, zero R table).
 * Precondition: na < 2^261 (e.g. 256-bit bip-schnorr-secp521r1 Schnorr challenge e). */
static void p521_ecmult_short_a(p521_gej *r, const p521_ge *a, const p521_scalar *na, const p521_scalar *ng) {
#ifdef EXHAUSTIVE_TEST_ORDER
    p521_gej aj;
    p521_gej_set_ge(&aj, a);
    p521_ecmult(r, &aj, na, ng);
#else
    signed char wnaf_na[P521_WNAF_HALF_LEN];
    p521_wnaf_g_t wnaf_ng0[P521_WNAF_HALF_LEN];
    p521_wnaf_g_t wnaf_ng1[P521_WNAF_HALF_LEN];
    int bits_na = 0, bits_ng0 = 0, bits_ng1 = 0, bits = 0, i, pending_dbl = 0;
    p521_ge pre_a[SHORT_TABLE_SIZE_A];
    p521_fe zr[SHORT_TABLE_SIZE_A];
    p521_fe globalz, globalz_sq;
    const p521_fe *z_sq_ptr = NULL;
    p521_ge tmpa;

    if (na != NULL && !p521_scalar_is_zero(na) && a != NULL && !a->infinity) {
#ifdef VERIFY
        {
            unsigned char nabuf[66];
            p521_scalar_get_b66(nabuf, na);
            VERIFY_CHECK((nabuf[0] & 0xf0U) == 0);
            for (i = 0; i < 33; i++) {
                VERIFY_CHECK(nabuf[i] == 0);
            }
            VERIFY_CHECK((nabuf[33] & 0xe0U) == 0);
        }
#endif
        bits_na = p521_ecmult_wnaf_i8(wnaf_na, P521_WNAF_HALF_LEN, na, SHORT_WINDOW_A);
        if (bits_na > bits) bits = bits_na;
        if (!p521_coz_odd_multiples_globalz(SHORT_TABLE_SIZE_A, pre_a, zr, &globalz, a)) {
            p521_gej aj;
            p521_gej_set_ge(&aj, a);
            p521_ecmult_odd_multiples_table(SHORT_TABLE_SIZE_A, pre_a, zr, &globalz, &aj);
            p521_ge_table_set_globalz(SHORT_TABLE_SIZE_A, pre_a, zr);
        }
        p521_fe_sqr(&globalz_sq, &globalz);
        z_sq_ptr = &globalz_sq;
    }

    if (ng != NULL && !p521_scalar_is_zero(ng)) {
        p521_scalar w0, w1;
        p521_scalar_split_g(&w0, &w1, ng);
        bits_ng0 = p521_ecmult_wnaf_g(wnaf_ng0, P521_WNAF_HALF_LEN, &w0, WINDOW_G);
        bits_ng1 = p521_ecmult_wnaf_g(wnaf_ng1, P521_WNAF_HALF_LEN, &w1, WINDOW_G);
        if (bits_ng0 > bits) bits = bits_ng0;
        if (bits_ng1 > bits) bits = bits_ng1;
    }

    p521_gej_set_infinity(r);
    for (i = bits - 1; i >= 0; i--) {
        int n_a = (i < bits_na) ? wnaf_na[i] : 0;
        int n_g0 = (i < bits_ng0) ? wnaf_ng0[i] : 0;
        int n_g1 = (i < bits_ng1) ? wnaf_ng1[i] : 0;
        pending_dbl++;
        if (n_a || n_g0 || n_g1) {
            if (!r->infinity) {
                if (pending_dbl >= 3) {
                    p521_gej_tangent_double_n_var(r, pending_dbl, z_sq_ptr);
                } else {
                    while (pending_dbl > 0) {
                        p521_gej_double_z_var(r, r, z_sq_ptr);
                        pending_dbl--;
                    }
                }
            }
            pending_dbl = 0;
            if (n_a) {
                p521_ecmult_table_get_ge(&tmpa, pre_a, n_a, SHORT_WINDOW_A);
                p521_gej_add_ge_z_var(r, r, &tmpa, z_sq_ptr);
            }
            if (n_g0) {
                p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g, n_g0, WINDOW_G);
                if (z_sq_ptr != NULL) {
                    p521_gej_add_zinv_z_var(r, r, &tmpa, &globalz, z_sq_ptr);
                } else {
                    p521_gej_add_ge_var(r, r, &tmpa, NULL);
                }
            }
            if (n_g1) {
                p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g_261, n_g1, WINDOW_G);
                if (z_sq_ptr != NULL) {
                    p521_gej_add_zinv_z_var(r, r, &tmpa, &globalz, z_sq_ptr);
                } else {
                    p521_gej_add_ge_var(r, r, &tmpa, NULL);
                }
            }
        }
    }
    if (!r->infinity && pending_dbl > 0) {
        if (pending_dbl >= 3) {
            p521_gej_tangent_double_n_var(r, pending_dbl, z_sq_ptr);
        } else {
            while (pending_dbl > 0) {
                p521_gej_double_z_var(r, r, z_sq_ptr);
                pending_dbl--;
            }
        }
    }
    if (z_sq_ptr != NULL && !r->infinity) {
        p521_fe_mul(&r->z, &r->z, &globalz);
    }
#endif
}

/* Fast 2D Antipa Schnorr verification multiply:
 * Computes r = v * R + (u_neg ? -u : +u) * P + w * G in <= 262 doublings
 * using in-place Meloni Co-Z odd-multiples tables (4M+2S per entry), a SINGLE
 * batched field inversion for pre_R and pre_P, madd-2007-bl (7M+4S), and two
 * 261-bit precomputed generator tables (p521_pre_g, p521_pre_g_261). */
static void p521_ecmult_verify_antipa(p521_gej *r,
                                      const p521_ge *R, const p521_scalar *v,
                                      const p521_ge *P, const p521_scalar *u, int u_neg,
                                      const p521_scalar *w) {
    signed char wnaf_v[P521_WNAF_HALF_LEN];
    signed char wnaf_u[P521_WNAF_HALF_LEN];
    p521_wnaf_g_t wnaf_w0[P521_WNAF_HALF_LEN];
    p521_wnaf_g_t wnaf_w1[P521_WNAF_HALF_LEN];
    int bits_v = 0, bits_u = 0, bits_w0 = 0, bits_w1 = 0, bits = 0, i;
    p521_ge pre_R[ECMULT_TABLE_SIZE_A];
    p521_ge pre_P[ECMULT_TABLE_SIZE_A];
    p521_fe h_R[ECMULT_TABLE_SIZE_A], h_P[ECMULT_TABLE_SIZE_A];
    p521_fe zR, zP, zinv_R, zinv_P;
    p521_ge Peff, tmpa;
    p521_scalar w0, w1;
    int have_R = (!R->infinity && !p521_scalar_is_zero(v));
    int have_P = (!P->infinity && !p521_scalar_is_zero(u));
    int coz_ok_R = 0, coz_ok_P = 0;

    if (have_R) {
        bits_v = p521_ecmult_wnaf_i8(wnaf_v, P521_WNAF_HALF_LEN, v, WINDOW_A);
        if (bits_v > bits) bits = bits_v;
        coz_ok_R = p521_coz_odd_multiples_build(ECMULT_TABLE_SIZE_A, pre_R, h_R, &zR, R);
    }

    if (have_P) {
        bits_u = p521_ecmult_wnaf_i8(wnaf_u, P521_WNAF_HALF_LEN, u, WINDOW_A);
        if (bits_u > bits) bits = bits_u;
        if (u_neg) {
            p521_ge_neg(&Peff, P);
        } else {
            Peff = *P;
        }
        coz_ok_P = p521_coz_odd_multiples_build(ECMULT_TABLE_SIZE_A, pre_P, h_P, &zP, &Peff);
    }

    /* Batch-invert zR and zP using Montgomery's trick (1 field inversion total),
     * unwinding Co-Z tables in-place directly inside pre_R / pre_P. */
    if (have_R && have_P && coz_ok_R && coz_ok_P) {
        p521_fe prod, prod_inv;
        p521_fe_mul(&prod, &zR, &zP);
        p521_fe_inv_var(&prod_inv, &prod);
        p521_fe_mul(&zinv_R, &prod_inv, &zP);
        p521_fe_mul(&zinv_P, &prod_inv, &zR);
        p521_coz_odd_multiples_finish(ECMULT_TABLE_SIZE_A, pre_R, pre_R, h_R, &zinv_R, R);
        p521_coz_odd_multiples_finish(ECMULT_TABLE_SIZE_A, pre_P, pre_P, h_P, &zinv_P, &Peff);
    } else {
        if (have_R) {
            if (coz_ok_R) {
                p521_fe_inv_var(&zinv_R, &zR);
                p521_coz_odd_multiples_finish(ECMULT_TABLE_SIZE_A, pre_R, pre_R, h_R, &zinv_R, R);
            } else {
                p521_gej Rj;
                p521_gej_set_ge(&Rj, R);
                p521_ecmult_odd_multiples_table(ECMULT_TABLE_SIZE_A, pre_R, h_R, &zR, &Rj);
                p521_ge_table_set_globalz(ECMULT_TABLE_SIZE_A, pre_R, h_R);
                p521_fe_inv_var(&zinv_R, &zR);
                p521_ecmult_table_apply_zinv(ECMULT_TABLE_SIZE_A, pre_R, &zinv_R);
            }
        }
        if (have_P) {
            if (coz_ok_P) {
                p521_fe_inv_var(&zinv_P, &zP);
                p521_coz_odd_multiples_finish(ECMULT_TABLE_SIZE_A, pre_P, pre_P, h_P, &zinv_P, &Peff);
            } else {
                p521_gej Pj;
                p521_gej_set_ge(&Pj, &Peff);
                p521_ecmult_odd_multiples_table(ECMULT_TABLE_SIZE_A, pre_P, h_P, &zP, &Pj);
                p521_ge_table_set_globalz(ECMULT_TABLE_SIZE_A, pre_P, h_P);
                p521_fe_inv_var(&zinv_P, &zP);
                p521_ecmult_table_apply_zinv(ECMULT_TABLE_SIZE_A, pre_P, &zinv_P);
            }
        }
    }

    if (!p521_scalar_is_zero(w)) {
        p521_scalar_split_g(&w0, &w1, w);
        bits_w0 = p521_ecmult_wnaf_g(wnaf_w0, P521_WNAF_HALF_LEN, &w0, WINDOW_G);
        bits_w1 = p521_ecmult_wnaf_g(wnaf_w1, P521_WNAF_HALF_LEN, &w1, WINDOW_G);
        if (bits_w0 > bits) bits = bits_w0;
        if (bits_w1 > bits) bits = bits_w1;
    }

    p521_gej_set_infinity(r);
    for (i = bits - 1; i >= 0; i--) {
        int n;
        p521_gej_double_var(r, r, NULL);
        if (i < bits_v && (n = wnaf_v[i])) {
            p521_ecmult_table_get_ge(&tmpa, pre_R, n, WINDOW_A);
            p521_gej_add_ge_var(r, r, &tmpa, NULL);
        }
        if (i < bits_u && (n = wnaf_u[i])) {
            p521_ecmult_table_get_ge(&tmpa, pre_P, n, WINDOW_A);
            p521_gej_add_ge_var(r, r, &tmpa, NULL);
        }
        if (i < bits_w0 && (n = wnaf_w0[i])) {
            p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g, n, WINDOW_G);
            p521_gej_add_ge_var(r, r, &tmpa, NULL);
        }
        if (i < bits_w1 && (n = wnaf_w1[i])) {
            p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g_261, n, WINDOW_G);
            p521_gej_add_ge_var(r, r, &tmpa, NULL);
        }
    }
}

/* Zero-scratch embedded-friendly fallback for multi-scalar multiplication
 * (matches upstream secp256k1_ecmult_multi_simple_var; folds inp_g_sc into the
 * first active point's p521_ecmult call to avoid a separate generator pass). */
static int p521_ecmult_multi_simple_var(p521_gej *r, const p521_scalar *inp_g_sc, p521_ecmult_multi_callback cb, void *cbdata, size_t n) {
    size_t i;
    p521_gej acc;
    const p521_scalar *g_sc = (inp_g_sc != NULL && !p521_scalar_is_zero(inp_g_sc)) ? inp_g_sc : NULL;

    p521_gej_set_infinity(&acc);

    for (i = 0; i < n; i++) {
        p521_scalar sc;
        p521_ge pt;
        if (!cb(&sc, &pt, i, cbdata)) {
            return 0;
        }
        if (!p521_scalar_is_zero(&sc) && !pt.infinity) {
            p521_gej ptj, prod;
            p521_gej_set_ge(&ptj, &pt);
            p521_ecmult(&prod, &ptj, &sc, g_sc);
            g_sc = NULL;
            p521_gej_add_var(&acc, &acc, &prod, NULL);
        }
    }

    if (g_sc != NULL) {
        p521_ecmult(&acc, NULL, NULL, g_sc);
    }

    *r = acc;
    return 1;
}

/* Number of distinct scratch allocations in p521_ecmult_strauss_batch and
 * upstream-compatible per-batch point cap. */
#define P521_STRAUSS_SCRATCH_OBJECTS 8
#define P521_ECMULT_MAX_POINTS_PER_BATCH 5000000UL

static size_t p521_strauss_per_point_bytes(void) {
    return (size_t)ECMULT_TABLE_SIZE_A * sizeof(p521_ge)
        + (size_t)P521_WNAF_LEN * sizeof(signed char)
        + 3 * sizeof(p521_fe)      /* zs, zinvs, prefix */
        + sizeof(int)              /* wbits */
        + sizeof(size_t);          /* active_idx */
}

static size_t p521_strauss_max_points(const secp256k1_callback *error_callback, secp256k1_scratch *scratch) {
    size_t fixed = (size_t)ECMULT_TABLE_SIZE_A * sizeof(p521_fe); /* zr */
    size_t avail, max_pts;
    if (scratch == NULL) {
        return 0;
    }
    avail = secp256k1_scratch_max_allocation(error_callback, scratch, P521_STRAUSS_SCRATCH_OBJECTS);
    if (avail <= fixed) {
        return 0;
    }
    max_pts = (avail - fixed) / p521_strauss_per_point_bytes();
    if (max_pts > (size_t)P521_ECMULT_MAX_POINTS_PER_BATCH) {
        max_pts = (size_t)P521_ECMULT_MAX_POINTS_PER_BATCH;
    }
    return max_pts;
}

SECP256K1_INLINE static void p521_ecmult_flush_dbl(p521_gej *r, int *pending_dbl) {
    if (*pending_dbl >= 3) {
        p521_gej_tangent_double_n_var(r, *pending_dbl, NULL);
        *pending_dbl = 0;
    } else {
        while (*pending_dbl > 0) {
            p521_gej_double_var(r, r, NULL);
            (*pending_dbl)--;
        }
    }
}

/* Scratch-allocated batch Strauss multi-scalar multiplication (~1.6-1.7 KB own frame,
 * well under the 5120 B embedded stack gate). Evaluates a single chunk of `chunk` points
 * starting at callback index `offset`, optionally folding `inp_g_sc * G` (split via
 * p521_pre_g / p521_pre_g_261) into the same doubling loop with tangent-coordinate
 * repeated doubling. */
static P521_NOINLINE int p521_ecmult_strauss_batch(const secp256k1_callback *error_callback, secp256k1_scratch *scratch,
                                     p521_gej *r, const p521_scalar *inp_g_sc, p521_ecmult_multi_callback cb, void *cbdata,
                                     size_t offset, size_t chunk) {
    size_t cp;
    p521_ge *pre;
    p521_fe *zr, *zs, *zinvs, *prefix;
    signed char *wnafs;
    int *wbits;
    size_t *active_idx;
    size_t k, count = 0;
    int max_bits = 0, bit;
#ifndef EXHAUSTIVE_TEST_ORDER
    p521_wnaf_g_t wnaf_g0[P521_WNAF_HALF_LEN];
    p521_wnaf_g_t wnaf_g1[P521_WNAF_HALF_LEN];
    int bits_g0 = 0, bits_g1 = 0;
#else
    (void)inp_g_sc;
#endif

    if (scratch == NULL) {
        return 0;
    }
    if (chunk == 0 || chunk > (size_t)P521_ECMULT_MAX_POINTS_PER_BATCH) {
        return 0;
    }
    cp = secp256k1_scratch_checkpoint(error_callback, scratch);

    pre = (p521_ge *)secp256k1_scratch_alloc(error_callback, scratch, chunk * (size_t)ECMULT_TABLE_SIZE_A * sizeof(p521_ge));
    zr = (p521_fe *)secp256k1_scratch_alloc(error_callback, scratch, (size_t)ECMULT_TABLE_SIZE_A * sizeof(p521_fe));
    zs = (p521_fe *)secp256k1_scratch_alloc(error_callback, scratch, chunk * sizeof(p521_fe));
    zinvs = (p521_fe *)secp256k1_scratch_alloc(error_callback, scratch, chunk * sizeof(p521_fe));
    prefix = (p521_fe *)secp256k1_scratch_alloc(error_callback, scratch, chunk * sizeof(p521_fe));
    wnafs = (signed char *)secp256k1_scratch_alloc(error_callback, scratch, chunk * (size_t)P521_WNAF_LEN * sizeof(signed char));
    wbits = (int *)secp256k1_scratch_alloc(error_callback, scratch, chunk * sizeof(int));
    active_idx = (size_t *)secp256k1_scratch_alloc(error_callback, scratch, chunk * sizeof(size_t));

    if (pre == NULL || zr == NULL || zs == NULL || zinvs == NULL ||
        prefix == NULL || wnafs == NULL || wbits == NULL || active_idx == NULL) {
        secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
        return 0;
    }

    for (k = 0; k < chunk; k++) {
        p521_scalar sc;
        p521_ge pt;
        wbits[k] = 0;
        if (!cb(&sc, &pt, offset + k, cbdata)) {
            secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
            return 0;
        }
        if (!p521_scalar_is_zero(&sc) && !pt.infinity) {
            p521_ge *pre_k = pre + k * (size_t)ECMULT_TABLE_SIZE_A;
            signed char *wnaf_k = wnafs + k * (size_t)P521_WNAF_LEN;
            int coz_ok = 0;
            wbits[k] = p521_ecmult_wnaf_i8(wnaf_k, P521_WNAF_LEN, &sc, WINDOW_A);
            if (wbits[k] > max_bits) max_bits = wbits[k];
            coz_ok = p521_coz_odd_multiples_globalz(ECMULT_TABLE_SIZE_A, pre_k, zr, &zs[k], &pt);
            if (!coz_ok) {
                p521_gej pj;
                p521_gej_set_ge(&pj, &pt);
                p521_ecmult_odd_multiples_table(ECMULT_TABLE_SIZE_A, pre_k, zr, &zs[k], &pj);
                p521_ge_table_set_globalz(ECMULT_TABLE_SIZE_A, pre_k, zr);
            }
            active_idx[count] = k;
            if (count == 0) {
                prefix[0] = zs[k];
            } else {
                p521_fe_mul(&prefix[count], &prefix[count - 1], &zs[k]);
            }
            count++;
        }
    }

#ifndef EXHAUSTIVE_TEST_ORDER
    if (inp_g_sc != NULL && !p521_scalar_is_zero(inp_g_sc)) {
        p521_scalar g0, g1;
        p521_scalar_split_g(&g0, &g1, inp_g_sc);
        bits_g0 = p521_ecmult_wnaf_g(wnaf_g0, P521_WNAF_HALF_LEN, &g0, WINDOW_G);
        bits_g1 = p521_ecmult_wnaf_g(wnaf_g1, P521_WNAF_HALF_LEN, &g1, WINDOW_G);
        if (bits_g0 > max_bits) max_bits = bits_g0;
        if (bits_g1 > max_bits) max_bits = bits_g1;
    }
#endif

    /* Batch invert all active zs[k] with Montgomery's trick (1 fe_inv_var per chunk). */
    if (count > 0) {
        p521_fe u;
        size_t m;
        p521_fe_inv_var(&u, &prefix[count - 1]);
        for (m = count - 1; m > 0; m--) {
            size_t idx = active_idx[m];
            p521_fe_mul(&zinvs[idx], &prefix[m - 1], &u);
            p521_fe_mul(&u, &u, &zs[idx]);
        }
        zinvs[active_idx[0]] = u;
        for (m = 0; m < count; m++) {
            size_t idx = active_idx[m];
            p521_ecmult_table_apply_zinv(ECMULT_TABLE_SIZE_A, pre + idx * (size_t)ECMULT_TABLE_SIZE_A, &zinvs[idx]);
        }
    }

    p521_gej_set_infinity(r);
    if (max_bits > 0) {
        p521_ge tmpa;
        int pending_dbl = 0;
        for (bit = max_bits - 1; bit >= 0; bit--) {
            size_t m;
            if (!r->infinity) {
                pending_dbl++;
            }
            for (m = 0; m < count; m++) {
                size_t idx = active_idx[m];
                if (bit < wbits[idx]) {
                    int w = (int)wnafs[idx * (size_t)P521_WNAF_LEN + (size_t)bit];
                    if (w != 0) {
                        p521_ecmult_flush_dbl(r, &pending_dbl);
                        p521_ecmult_table_get_ge(&tmpa, pre + idx * (size_t)ECMULT_TABLE_SIZE_A, w, WINDOW_A);
                        p521_gej_add_ge_var(r, r, &tmpa, NULL);
                    }
                }
            }
#ifndef EXHAUSTIVE_TEST_ORDER
            if (bit < bits_g0 && wnaf_g0[bit] != 0) {
                p521_ecmult_flush_dbl(r, &pending_dbl);
                p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g, wnaf_g0[bit], WINDOW_G);
                p521_gej_add_ge_var(r, r, &tmpa, NULL);
            }
            if (bit < bits_g1 && wnaf_g1[bit] != 0) {
                p521_ecmult_flush_dbl(r, &pending_dbl);
                p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g_261, wnaf_g1[bit], WINDOW_G);
                p521_gej_add_ge_var(r, r, &tmpa, NULL);
            }
#endif
        }
        p521_ecmult_flush_dbl(r, &pending_dbl);
    }

    secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
    return 1;
}

#ifndef EXHAUSTIVE_TEST_ORDER

/* Variable-time bit length of scalar a (0 for zero, 1..521 otherwise). */
static int p521_scalar_bitlen_var(const p521_scalar *a) {
    int i;
    for (i = P521_SC_WORDS - 1; i >= 0; i--) {
        uint64_t w = a->d[i];
        if (w != 0) {
            int bits = i * 64;
            while (w != 0) {
                bits++;
                w >>= 1;
            }
            return bits;
        }
    }
    return 0;
}

/* Zero-copy batched affine addition directly from a signed comb table:
 * acc[i] += sign(code[i]) * tbl[idx(code[i])] for i = 0..n-1 in 5M + 1S per
 * active pair using a single Montgomery field inversion.
 * Requires finite tbl entries and magnitude <= 1 on acc and tbl coordinates.
 * Keeps acc[i].x, acc[i].y at magnitude <= 1. Skips infinity acc[i] lanes
 * cleanly; returns 0 immediately on any x1 == x2 collision (leaving acc
 * partially updated, which is fine because callers discard acc on 0). */
static int p521_ge_add_batch_affine_indexed(p521_ge *acc, const p521_ge *tbl,
                                            const unsigned char *code, unsigned int mask,
                                            size_t n, p521_fe *dx, p521_fe *prefix, size_t *active) {
    size_t i, m = 0;
    p521_fe u;

    for (i = 0; i < n; i++) {
        unsigned int c = code[i];
        unsigned int idx = (c & 1U) ? ((c >> 1) ^ mask) : (c >> 1);
        if (acc[i].infinity) {
            acc[i] = tbl[idx];
            if (c & 1U) {
                p521_fe_negate(&acc[i].y, &acc[i].y, 1);
                p521_fe_normalize_weak(&acc[i].y);
            }
            continue;
        }
        p521_fe_sub(&dx[m], &tbl[idx].x, &acc[i].x, 1);
        if (m == 0) {
            prefix[0] = dx[0];
        } else {
            p521_fe_mul(&prefix[m], &prefix[m - 1], &dx[m]);
        }
        active[m] = i;
        m++;
    }
    if (m == 0) {
        return 1;
    }
    if (EXPECT(p521_fe_normalizes_to_zero_var(&prefix[m - 1]), 0)) {
        return 0;
    }

    p521_fe_inv_var(&u, &prefix[m - 1]);
    while (m > 0) {
        size_t k = m - 1;
        size_t ai = active[k];
        unsigned int c = code[ai];
        unsigned int idx = (c & 1U) ? ((c >> 1) ^ mask) : (c >> 1);
        p521_fe inv_dx, dy, lam, lam2, xsum, x3, t, y3;
        if (k > 0) {
            p521_fe_mul(&inv_dx, &prefix[k - 1], &u);
            p521_fe_mul(&u, &u, &dx[k]);
        } else {
            inv_dx = u;
        }
        if (c & 1U) {
            dy = tbl[idx].y;
            p521_fe_add(&dy, &acc[ai].y);
            p521_fe_negate(&dy, &dy, 2);
        } else {
            p521_fe_sub(&dy, &tbl[idx].y, &acc[ai].y, 1);
        }
        p521_fe_mul(&lam, &dy, &inv_dx);
        p521_fe_sqr(&lam2, &lam);
        xsum = acc[ai].x;
        p521_fe_add(&xsum, &tbl[idx].x);
        p521_fe_sub(&x3, &lam2, &xsum, 2);
        p521_fe_normalize_weak(&x3);
        p521_fe_sub(&t, &acc[ai].x, &x3, 1);
        p521_fe_mul(&y3, &lam, &t);
        p521_fe_sub(&y3, &y3, &acc[ai].y, 1);
        p521_fe_normalize_weak(&y3);
        acc[ai].x = x3;
        acc[ai].y = y3;
        acc[ai].infinity = 0;
        m--;
    }
    return 1;
}

/* Multi-group layer-batched paired affine comb table builder:
 * For each group g (size sz_g = min(group_sz, total_rem - g*group_sz)), builds
 *   tbl_g[idx] = pts[idxs[off]] + sum_{j=1}^{sz_g-1} ((idx >> (j-1)) & 1 ? -pts[idxs[off+j]] : +pts[idxs[off+j]])
 * at tbls[g * stride ..] (2^(sz_g - 1) finite entries, magnitude <= 1).
 * Caller must supply tbls capacity >= n_groups * stride and dx/prefix capacity
 * >= n_groups * (1 << (group_sz - 2)) (or >= 1 when group_sz == 1).
 * Shares ONE Montgomery inversion per layer across ALL n_groups tables (max_sz - 1
 * inversions total). Returns 0 immediately on any x-collision. */
static int p521_comb_build_groups_affine(p521_ge *tbls, size_t stride,
                                         const p521_ge *pts, const size_t *idxs,
                                         size_t group_sz, size_t n_groups, size_t total_rem,
                                         p521_fe *dx, p521_fe *prefix) {
    size_t g, max_sz = 0, layer;
    VERIFY_CHECK(group_sz >= 1 && group_sz <= 8 && n_groups >= 1);
    for (g = 0; g < n_groups; g++) {
        size_t off = g * group_sz;
        size_t sz_g = (total_rem - off < group_sz) ? (total_rem - off) : group_sz;
        p521_ge *t = tbls + g * stride;
        VERIFY_CHECK(!pts[idxs[off]].infinity);
        t[0] = pts[idxs[off]];
        p521_fe_normalize_weak(&t[0].x);
        p521_fe_normalize_weak(&t[0].y);
        t[0].infinity = 0;
        if (sz_g > max_sz) {
            max_sz = sz_g;
        }
    }
    for (layer = 1; layer < max_sz; layer++) {
        size_t m = (size_t)1 << (layer - 1);
        size_t total = 0, k;
        p521_fe u;
        for (g = 0; g < n_groups; g++) {
            size_t off = g * group_sz;
            size_t sz_g = (total_rem - off < group_sz) ? (total_rem - off) : group_sz;
            p521_ge *t;
            p521_fe px;
            if (layer >= sz_g) {
                continue;
            }
            t = tbls + g * stride;
            px = pts[idxs[off + layer]].x;
            p521_fe_normalize_weak(&px);
            for (k = 0; k < m; k++) {
                p521_fe_sub(&dx[total], &px, &t[k].x, 1);
                if (total == 0) {
                    prefix[0] = dx[0];
                } else {
                    p521_fe_mul(&prefix[total], &prefix[total - 1], &dx[total]);
                }
                total++;
            }
        }
        if (total == 0) {
            continue;
        }
        if (EXPECT(p521_fe_normalizes_to_zero_var(&prefix[total - 1]), 0)) {
            return 0;
        }
        p521_fe_inv_var(&u, &prefix[total - 1]);
        g = n_groups;
        while (g > 0) {
            size_t off, sz_g;
            p521_ge *t;
            p521_fe px, py;
            g--;
            off = g * group_sz;
            sz_g = (total_rem - off < group_sz) ? (total_rem - off) : group_sz;
            if (layer >= sz_g) {
                continue;
            }
            t = tbls + g * stride;
            px = pts[idxs[off + layer]].x;
            py = pts[idxs[off + layer]].y;
            p521_fe_normalize_weak(&px);
            p521_fe_normalize_weak(&py);
            for (k = m; k > 0; k--) {
                size_t j = k - 1;
                p521_fe inv_dx, x1, y1, xsum, dy, lam, x3, tf, y3;
                total--;
                if (total > 0) {
                    p521_fe_mul(&inv_dx, &prefix[total - 1], &u);
                    p521_fe_mul(&u, &u, &dx[total]);
                } else {
                    inv_dx = u;
                }
                x1 = t[j].x;
                y1 = t[j].y;
                xsum = x1;
                p521_fe_add(&xsum, &px);

                /* +p -> t[j] */
                p521_fe_sub(&dy, &py, &y1, 1);
                p521_fe_mul(&lam, &dy, &inv_dx);
                p521_fe_sqr(&x3, &lam);
                p521_fe_sub(&x3, &x3, &xsum, 2);
                p521_fe_normalize_weak(&x3);
                p521_fe_sub(&tf, &x1, &x3, 1);
                p521_fe_mul(&y3, &lam, &tf);
                p521_fe_sub(&y3, &y3, &y1, 1);
                p521_fe_normalize_weak(&y3);
                t[j].x = x3;
                t[j].y = y3;
                t[j].infinity = 0;

                /* -p -> t[m + j]: dy = -py - y1 = -(py + y1) */
                dy = py;
                p521_fe_add(&dy, &y1);
                p521_fe_negate(&dy, &dy, 2);
                p521_fe_mul(&lam, &dy, &inv_dx);
                p521_fe_sqr(&x3, &lam);
                p521_fe_sub(&x3, &x3, &xsum, 2);
                p521_fe_normalize_weak(&x3);
                p521_fe_sub(&tf, &x1, &x3, 1);
                p521_fe_mul(&y3, &lam, &tf);
                p521_fe_sub(&y3, &y3, &y1, 1);
                p521_fe_normalize_weak(&y3);
                t[m + j].x = x3;
                t[m + j].y = y3;
                t[m + j].infinity = 0;
            }
        }
    }
    return 1;
}

/* Accumulate one fixed-bitlength tier of shared-tooth affine comb groups.
 * Batches table construction across as many groups as fit in (tbl_cap, dx_cap)
 * and accumulates without copying points out of tbl.
 * Caller guarantees every scalar in idxs[0..count-1] is nonzero, has
 * bitlen <= tier_L, and (if tier_L == 521) is not n - 1. */
static int p521_comb_accum_tier(p521_ge *acc, p521_gej *fix_acc,
                                const p521_ge *pts, const p521_scalar *scs,
                                const size_t *idxs, size_t count,
                                int tier_L, size_t group_sz,
                                p521_ge *tbl, size_t tbl_cap,
                                p521_fe *dx, p521_fe *prefix, size_t dx_cap,
                                size_t *active, unsigned char *code) {
    size_t stride, max_half, by_tbl, by_dx, max_batch, pos = 0;
    int band;

    VERIFY_CHECK(group_sz >= 1 && group_sz <= 8 && tier_L >= 1 && tier_L <= 521);
    stride = (size_t)1 << (group_sz - 1);
    max_half = (group_sz > 1) ? ((size_t)1 << (group_sz - 2)) : 1U;
    by_tbl = tbl_cap / stride;
    by_dx = dx_cap / max_half;
    max_batch = (by_tbl < by_dx) ? by_tbl : by_dx;
    band = (dx_cap >= (size_t)tier_L) ? tier_L : (int)dx_cap;

    VERIFY_CHECK(max_batch >= 1);
    if (max_batch < 1) {
        return 0;
    }
    while (pos < count) {
        size_t rem = count - pos;
        size_t n_groups = (rem + group_sz - 1) / group_sz;
        size_t g;
        if (n_groups > max_batch) {
            n_groups = max_batch;
        }
        if (!p521_comb_build_groups_affine(tbl, stride, pts, idxs + pos, group_sz, n_groups, rem, dx, prefix)) {
            return 0;
        }
        for (g = 0; g < n_groups; g++) {
            size_t off = g * group_sz;
            size_t sz = (rem - off < group_sz) ? (rem - off) : group_sz;
            unsigned int mask = (sz > 1) ? ((1U << (sz - 1)) - 1U) : 0U;
            size_t j;
            int b;

            memset(code, 0, (size_t)tier_L);
            for (j = 0; j < sz; j++) {
                size_t pi = idxs[pos + off + j];
                p521_scalar kp = scs[pi];
                unsigned char bit_mask = (unsigned char)(1U << j);
                if (p521_scalar_is_even(&kp)) {
                    p521_ge neg_q;
                    p521_ge_neg(&neg_q, &pts[pi]);
                    p521_gej_add_ge_var(fix_acc, fix_acc, &neg_q, NULL);
                    p521_scalar_add(&kp, &kp, &p521_scalar_one);
                }
                /* Exact signed +-1 recoding of odd kp in [1, 2^tier_L - 1]:
                 * bit b has sign -1 iff bit (b+1) of kp is 0 (top bit L-1 is +1). */
                for (b = 0; b < tier_L - 1; b++) {
                    unsigned int sb = (unsigned int)(b + 1);
                    if (((kp.d[sb >> 6] >> (sb & 63U)) & 1ULL) == 0ULL) {
                        code[b] |= bit_mask;
                    }
                }
            }
            for (b = 0; b < tier_L; b += band) {
                int blen = (tier_L - b < band) ? (tier_L - b) : band;
                if (!p521_ge_add_batch_affine_indexed(&acc[b], tbl + g * stride, code + b, mask,
                                                      (size_t)blen, dx, prefix, active)) {
                    return 0;
                }
            }
        }
        pos += n_groups * group_sz;
    }
    return 1;
}

#define P521_BATCH_COMB_SCRATCH_OBJECTS 9

static size_t p521_batch_comb_min_scratch_bytes(size_t n) {
    return (521U + 128U) * sizeof(p521_ge)
        + (128U + 128U) * sizeof(p521_fe)
        + (128U + 3U * n) * sizeof(size_t)
        + 521U;
}

/* Batched-affine shared-tooth comb MSM (variable time, scratch-backed).
 * Computes r = (inp_g_sc ? inp_g_sc * G : O) + sum_{i=0}^{n-1} scs[i] * pts[i]
 * using 5M+1S Montgomery-batched affine additions and layer-batched paired
 * group tables (upsizing automatically within caller scratch).
 * Keeps every large buffer in scratch (< 2 KB own stack frame).
 * Returns 1 on success, 0 on insufficient scratch or x-collision (caller falls
 * back to complete p521_ecmult_strauss_batch). */
static P521_NOINLINE int p521_ecmult_batch_comb(
    const secp256k1_callback *error_callback,
    secp256k1_scratch *scratch,
    p521_gej *r,
    const p521_scalar *inp_g_sc,
    const p521_ge *pts,
    const p521_scalar *scs,
    size_t n
) {
    size_t cp, i, avail, tbl_cap = 128U, dx_cap = 128U;
    size_t n_short = 0, n_med = 0, n_full = 0;
    p521_ge *acc, *tbl;
    p521_fe *dx, *prefix;
    size_t *active, *idx_short, *idx_med, *idx_full;
    unsigned char *code;
    p521_gej fix_acc;
    p521_wnaf_g_t wnaf_g0[P521_WNAF_HALF_LEN];
    p521_wnaf_g_t wnaf_g1[P521_WNAF_HALF_LEN];
    int bits_g0 = 0, bits_g1 = 0, max_tier_L = 0, max_L = 0, b, pending_dbl = 0;

    if (scratch == NULL || n == 0 || n > (size_t)P521_ECMULT_MAX_POINTS_PER_BATCH) {
        return 0;
    }
    avail = secp256k1_scratch_max_allocation(error_callback, scratch, P521_BATCH_COMB_SCRATCH_OBJECTS);
    if (avail < p521_batch_comb_min_scratch_bytes(n)) {
        return 0;
    }
    /* Upsize table & batch buffers opportunistically when caller scratch permits
     * (1024/521 fits 8 full group-8 tables and single-inversion 521-bit bands in 512 KB). */
    {
        size_t base_n = 521U * sizeof(p521_ge) + 3U * n * sizeof(size_t) + 521U;
        size_t full_extra = 1024U * sizeof(p521_ge) + 2U * 521U * sizeof(p521_fe) + 521U * sizeof(size_t);
        size_t med_extra = 512U * sizeof(p521_ge) + 2U * 384U * sizeof(p521_fe) + 384U * sizeof(size_t);
        if (avail >= base_n + full_extra) {
            tbl_cap = 1024U;
            dx_cap = 521U;
        } else if (avail >= base_n + med_extra) {
            tbl_cap = 512U;
            dx_cap = 384U;
        }
    }
    cp = secp256k1_scratch_checkpoint(error_callback, scratch);

    acc = (p521_ge *)secp256k1_scratch_alloc(error_callback, scratch, 521U * sizeof(p521_ge));
    tbl = (p521_ge *)secp256k1_scratch_alloc(error_callback, scratch, tbl_cap * sizeof(p521_ge));
    dx = (p521_fe *)secp256k1_scratch_alloc(error_callback, scratch, dx_cap * sizeof(p521_fe));
    prefix = (p521_fe *)secp256k1_scratch_alloc(error_callback, scratch, dx_cap * sizeof(p521_fe));
    active = (size_t *)secp256k1_scratch_alloc(error_callback, scratch, dx_cap * sizeof(size_t));
    idx_short = (size_t *)secp256k1_scratch_alloc(error_callback, scratch, n * sizeof(size_t));
    idx_med = (size_t *)secp256k1_scratch_alloc(error_callback, scratch, n * sizeof(size_t));
    idx_full = (size_t *)secp256k1_scratch_alloc(error_callback, scratch, n * sizeof(size_t));
    code = (unsigned char *)secp256k1_scratch_alloc(error_callback, scratch, 521U);

    if (acc == NULL || tbl == NULL || dx == NULL || prefix == NULL ||
        active == NULL || idx_short == NULL || idx_med == NULL || idx_full == NULL || code == NULL) {
        secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
        return 0;
    }

    p521_gej_set_infinity(&fix_acc);
    for (i = 0; i < n; i++) {
        int bl;
        if (pts[i].infinity) {
            continue;
        }
        bl = p521_scalar_bitlen_var(&scs[i]);
        if (bl == 0) {
            continue;
        }
        if (bl <= 128) {
            idx_short[n_short++] = i;
        } else if (bl <= 384) {
            idx_med[n_med++] = i;
        } else {
            p521_scalar neg_s;
            p521_scalar_negate(&neg_s, &scs[i]);
            if (p521_scalar_is_one(&neg_s)) {
                p521_ge neg_q;
                p521_ge_neg(&neg_q, &pts[i]);
                p521_gej_add_ge_var(&fix_acc, &fix_acc, &neg_q, NULL);
            } else {
                idx_full[n_full++] = i;
            }
        }
    }

    if (n_full > 0) {
        max_tier_L = 521;
    } else if (n_med > 0) {
        max_tier_L = 384;
    } else if (n_short > 0) {
        max_tier_L = 128;
    }

    for (b = 0; b < max_tier_L; b++) {
        p521_ge_set_infinity(&acc[b]);
    }

    if (n_short > 0 && !p521_comb_accum_tier(acc, &fix_acc, pts, scs, idx_short, n_short,
                                              128, 6, tbl, tbl_cap, dx, prefix, dx_cap, active, code)) {
        secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
        return 0;
    }
    if (n_med > 0 && !p521_comb_accum_tier(acc, &fix_acc, pts, scs, idx_med, n_med,
                                            384, 8, tbl, tbl_cap, dx, prefix, dx_cap, active, code)) {
        secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
        return 0;
    }
    if (n_full > 0 && !p521_comb_accum_tier(acc, &fix_acc, pts, scs, idx_full, n_full,
                                             521, 8, tbl, tbl_cap, dx, prefix, dx_cap, active, code)) {
        secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
        return 0;
    }

    max_L = max_tier_L;
    if (inp_g_sc != NULL && !p521_scalar_is_zero(inp_g_sc)) {
        p521_scalar g0, g1;
        p521_scalar_split_g(&g0, &g1, inp_g_sc);
        bits_g0 = p521_ecmult_wnaf_g(wnaf_g0, P521_WNAF_HALF_LEN, &g0, WINDOW_G);
        bits_g1 = p521_ecmult_wnaf_g(wnaf_g1, P521_WNAF_HALF_LEN, &g1, WINDOW_G);
        if (bits_g0 > max_L) max_L = bits_g0;
        if (bits_g1 > max_L) max_L = bits_g1;
    }

    p521_gej_set_infinity(r);
    for (b = max_L - 1; b >= 0; b--) {
        int have_acc = (b < max_tier_L && !acc[b].infinity);
        int ng0 = (b < bits_g0) ? wnaf_g0[b] : 0;
        int ng1 = (b < bits_g1) ? wnaf_g1[b] : 0;
        pending_dbl++;
        if (have_acc || ng0 || ng1) {
            p521_ge tmpa;
            p521_ecmult_flush_dbl(r, &pending_dbl);
            if (have_acc) {
                p521_gej_add_ge_var(r, r, &acc[b], NULL);
            }
            if (ng0) {
                p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g, ng0, WINDOW_G);
                p521_gej_add_ge_var(r, r, &tmpa, NULL);
            }
            if (ng1) {
                p521_ecmult_table_get_ge_storage(&tmpa, p521_pre_g_261, ng1, WINDOW_G);
                p521_gej_add_ge_var(r, r, &tmpa, NULL);
            }
        }
    }
    p521_ecmult_flush_dbl(r, &pending_dbl);
    if (!fix_acc.infinity) {
        p521_gej_add_var(r, r, &fix_acc, NULL);
    }

    secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
    return 1;
}

#endif /* !EXHAUSTIVE_TEST_ORDER */

/* Strauss + simple fallback (never invokes p521_ecmult_batch_comb, avoiding
 * double retry when callers already tried the comb fast path). */
static int p521_ecmult_multi_strauss_var(const secp256k1_callback *error_callback, secp256k1_scratch *scratch, p521_gej *r, const p521_scalar *inp_g_sc, p521_ecmult_multi_callback cb, void *cbdata, size_t n) {
    size_t max_chunk, i;
    p521_gej acc;

    if (scratch == NULL || n <= 1) {
        return p521_ecmult_multi_simple_var(r, inp_g_sc, cb, cbdata, n);
    }

    max_chunk = p521_strauss_max_points(error_callback, scratch);
    if (max_chunk < 2) {
        return p521_ecmult_multi_simple_var(r, inp_g_sc, cb, cbdata, n);
    }

#ifdef EXHAUSTIVE_TEST_ORDER
    if (inp_g_sc != NULL && !p521_scalar_is_zero(inp_g_sc)) {
        p521_ecmult(&acc, NULL, NULL, inp_g_sc);
    } else {
        p521_gej_set_infinity(&acc);
    }
#else
    p521_gej_set_infinity(&acc);
#endif

    i = 0;
    while (i < n) {
        p521_gej chunk_acc;
        size_t chunk = (n - i > max_chunk) ? max_chunk : (n - i);
#ifdef EXHAUSTIVE_TEST_ORDER
        const p521_scalar *chunk_g = NULL;
#else
        const p521_scalar *chunk_g = (i == 0) ? inp_g_sc : NULL;
#endif
        if (!p521_ecmult_strauss_batch(error_callback, scratch, &chunk_acc, chunk_g, cb, cbdata, i, chunk)) {
            return 0;
        }
        p521_gej_add_var(&acc, &acc, &chunk_acc, NULL);
        i += chunk;
    }

    *r = acc;
    return 1;
}

/* Multi-scalar multiplication: uses caller-supplied scratch space for batched
 * affine comb (when n >= 8 and scratch suffices) or Co-Z Strauss, and falls
 * back to low-stack p521_ecmult_multi_simple_var when scratch == NULL or too small. */
static int p521_ecmult_multi_var(const secp256k1_callback *error_callback, secp256k1_scratch *scratch, p521_gej *r, const p521_scalar *inp_g_sc, p521_ecmult_multi_callback cb, void *cbdata, size_t n) {
    if (scratch == NULL || n <= 1) {
        return p521_ecmult_multi_simple_var(r, inp_g_sc, cb, cbdata, n);
    }

#ifndef EXHAUSTIVE_TEST_ORDER
    if (n >= 8 && n <= (size_t)P521_ECMULT_MAX_POINTS_PER_BATCH) {
        size_t need = n * (sizeof(p521_ge) + sizeof(p521_scalar)) + p521_batch_comb_min_scratch_bytes(n);
        if (secp256k1_scratch_max_allocation(error_callback, scratch, 2 + P521_BATCH_COMB_SCRATCH_OBJECTS) >= need) {
            size_t cp = secp256k1_scratch_checkpoint(error_callback, scratch);
            p521_ge *pts = (p521_ge *)secp256k1_scratch_alloc(error_callback, scratch, n * sizeof(p521_ge));
            p521_scalar *scs = (p521_scalar *)secp256k1_scratch_alloc(error_callback, scratch, n * sizeof(p521_scalar));
            if (pts != NULL && scs != NULL) {
                size_t i;
                int cb_ok = 1;
                for (i = 0; i < n; i++) {
                    if (!cb(&scs[i], &pts[i], i, cbdata)) {
                        cb_ok = 0;
                        break;
                    }
                }
                if (!cb_ok) {
                    secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
                    return 0;
                }
                if (p521_ecmult_batch_comb(error_callback, scratch, r, inp_g_sc, pts, scs, n)) {
                    secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
                    return 1;
                }
            }
            secp256k1_scratch_apply_checkpoint(error_callback, scratch, cp);
        }
    }
#endif

    return p521_ecmult_multi_strauss_var(error_callback, scratch, r, inp_g_sc, cb, cbdata, n);
}

#endif /* P521_ECMULT_IMPL_H */

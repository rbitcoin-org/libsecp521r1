/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "assumptions.h"
#include "util.h"
#include "field_impl.h"
#include "scalar_impl.h"
#include "group_impl.h"
#include "chacha20.h"
#include "p521_testrand.h"
#include "testdata/secp521r1.h"

static int g_count = 64;

static void random_fe(p521_fe *x) {
    unsigned char bin[66];
    do {
        p521_testrand_b66_test(bin);
        bin[0] &= 0x01;
    } while (!p521_fe_set_bytes_limit(x, bin));
}

static void random_fe_non_zero(p521_fe *x) {
    do {
        random_fe(x);
    } while (p521_fe_is_zero(x));
}

static void random_scalar_order_test(p521_scalar *num) {
    unsigned char bin[66];
    int overflow = 0;
    do {
        p521_testrand_b66_test(bin);
        bin[0] &= 0x01;
        p521_scalar_set_b66(num, bin, &overflow);
    } while (overflow || p521_scalar_is_zero(num));
}

static void run_field_tests(void) {
    size_t i;
    int iter;
    unsigned char buf[66], buf2[66];
    p521_fe a, b, c, d, r, r2;

    /* 1. Ground-truth vectors from independent Python reference. */
    for (i = 0; i < sizeof(p521_fe_vecs) / sizeof(p521_fe_vecs[0]); i++) {
        const p521_fe_vec *v = &p521_fe_vecs[i];
        CHECK(p521_fe_set_bytes_limit(&a, v->a));
        CHECK(p521_fe_set_bytes_limit(&b, v->b));

        p521_fe_get_bytes(buf, &a);
        CHECK(memcmp(buf, v->a, 66) == 0);

        /* add */
        c = a; p521_fe_add(&c, &b); p521_fe_normalize(&c);
        p521_fe_get_bytes(buf, &c);
        CHECK(memcmp(buf, v->add, 66) == 0);

        /* sub (both negate+add and fused sub) */
        p521_fe_sub(&c, &a, &b, 1); p521_fe_normalize(&c);
        p521_fe_get_bytes(buf, &c);
        CHECK(memcmp(buf, v->sub, 66) == 0);

        /* sub2 */
        p521_fe_sub2(&c, &a, &b, 1);
        p521_fe_add(&c, &b);
        p521_fe_normalize(&c);
        p521_fe_get_bytes(buf, &c);
        CHECK(memcmp(buf, v->sub, 66) == 0);

        /* mul */
        p521_fe_mul(&c, &a, &b); p521_fe_normalize(&c);
        p521_fe_get_bytes(buf, &c);
        CHECK(memcmp(buf, v->mul, 66) == 0);

        /* sqr */
        p521_fe_sqr(&c, &a); p521_fe_normalize(&c);
        p521_fe_get_bytes(buf, &c);
        CHECK(memcmp(buf, v->sqr, 66) == 0);

        /* inv (CT and VT) */
        p521_fe_inv(&c, &a);
        p521_fe_inv_var(&d, &a);
        CHECK(p521_fe_equal(&c, &d));
        p521_fe_get_bytes(buf, &c);
        CHECK(memcmp(buf, v->inv, 66) == 0);

        /* sqrt on a^2 */
        p521_fe_sqr(&c, &a);
        CHECK(p521_fe_sqrt(&r, &c) == 1);
        p521_fe_sqr(&r2, &r);
        CHECK(p521_fe_equal(&r2, &c));
        CHECK(p521_fe_is_square_var(&c) == 1);
    }

    /* 2. Boundary / overflow checks for set_bytes_limit and set_bytes_mod. */
    memset(buf, 0xff, 66);
    buf[0] = 0x01; /* p = 2^521 - 1 -> MUST be rejected by set_bytes_limit */
    CHECK(p521_fe_set_bytes_limit(&a, buf) == 0);
    p521_fe_set_bytes_mod(&a, buf);
    CHECK(p521_fe_normalizes_to_zero(&a) == 1);
    CHECK(p521_fe_normalizes_to_zero_var(&a) == 1);

    buf[65] = 0xfe; /* p - 1 -> MUST be accepted */
    CHECK(p521_fe_set_bytes_limit(&a, buf) == 1);
    p521_fe_add_int(&a, 1);
    CHECK(p521_fe_normalizes_to_zero(&a) == 1);

    memset(buf, 0xff, 66); /* 2^528 - 1 = 128*p + 127 == 127 (mod p) */
    CHECK(p521_fe_set_bytes_limit(&a, buf) == 0);
    p521_fe_set_bytes_mod(&a, buf);
    p521_fe_set_int(&b, 127);
    CHECK(p521_fe_equal(&a, &b));

    buf[0] = 0x02; memset(buf + 1, 0, 65); /* 2^521 == 1 (mod p) */
    CHECK(p521_fe_set_bytes_limit(&a, buf) == 0);
    p521_fe_set_bytes_mod(&a, buf);
    p521_fe_set_int(&b, 1);
    CHECK(p521_fe_equal(&a, &b));

    /* Deterministic non-square test: p = 2^521 - 1 == 3 (mod 4), so -1 is a non-square. */
    p521_fe_set_int(&a, 1);
    p521_fe_negate(&a, &a, 1);
    p521_fe_normalize(&a);
    CHECK(p521_fe_is_square_var(&a) == 0);
    CHECK(p521_fe_sqrt(&r, &a) == 0);
    p521_fe_sqr(&r2, &r);
    CHECK(p521_fe_equal(&r2, &p521_fe_one));

    /* 3. Worst-case magnitude bounds stress test (MUL_MAG = 8, MAX_MAG = 32, fe_half = 16). */
    {
        p521_fe b8, b8b, b16, b32, prod, prod_norm;
        p521_fe_get_bounds(&b8, 8);
        p521_fe_get_bounds(&b8b, 8);
        p521_fe_mul(&prod, &b8, &b8b);
        c = b8; p521_fe_normalize(&c);
        p521_fe_sqr(&prod_norm, &c);
        CHECK(p521_fe_equal(&prod, &prod_norm));

        p521_fe_sqr(&prod, &b8);
        CHECK(p521_fe_equal(&prod, &prod_norm));

        /* Asymmetric non-zero magnitude-8 multiplication (exercises every folded column). */
        {
            p521_fe b7, na, nb, ma, mb, got, exp;
            p521_fe_get_bounds(&b7, 7);
            random_fe(&na);
            random_fe(&nb);
            ma = b7; p521_fe_add(&ma, &na);
            mb = b7; p521_fe_add(&mb, &nb);
            p521_fe_mul(&got, &ma, &mb);
            p521_fe_mul(&exp, &na, &nb);
            CHECK(p521_fe_equal(&got, &exp));
            p521_fe_sqr(&got, &ma);
            p521_fe_sqr(&exp, &na);
            CHECK(p521_fe_equal(&got, &exp));
        }

        p521_fe_get_bounds(&b16, 16);
        c = b16; p521_fe_half(&c);
        d = c; p521_fe_add(&d, &c);
        p521_fe_normalize(&b16);
        CHECK(p521_fe_equal(&b16, &d));

        p521_fe_get_bounds(&b32, 32);
        c = b32; p521_fe_normalize(&c);
        d = b32; p521_fe_normalize_var(&d);
        CHECK(p521_fe_equal(&c, &d));
        /* b32 is a multiple of p, so it normalizes to zero! */
        CHECK(p521_fe_normalizes_to_zero(&b32) == 1);
        CHECK(p521_fe_normalizes_to_zero_var(&b32) == 1);
        CHECK(p521_fe_is_zero(&c) == 1);
    }

    /* 4. Randomized algebraic identities + storage + cmov + sqrt/is_square. */
    for (iter = 0; iter < 4 * g_count; iter++) {
        p521_fe_storage sa, sb;
        int is_sq;
        random_fe(&a);
        random_fe(&b);

        /* storage roundtrip + storage_cmov */
        p521_fe_to_storage(&sa, &a);
        p521_fe_to_storage(&sb, &b);
        p521_fe_storage_cmov(&sa, &sb, 0);
        p521_fe_from_storage(&c, &sa);
        CHECK(p521_fe_equal(&c, &a));
        p521_fe_storage_cmov(&sa, &sb, 1);
        p521_fe_from_storage(&c, &sa);
        CHECK(p521_fe_equal(&c, &b));

        /* fe_cmov */
        c = a; p521_fe_cmov(&c, &b, 0); CHECK(p521_fe_equal(&c, &a));
        p521_fe_cmov(&c, &b, 1); CHECK(p521_fe_equal(&c, &b));

        /* half */
        c = a; p521_fe_half(&c);
        d = c; p521_fe_add(&d, &c);
        CHECK(p521_fe_equal(&a, &d));

        /* inv * a == 1 (or 0) */
        p521_fe_inv(&c, &a);
        p521_fe_inv_var(&d, &a);
        CHECK(p521_fe_equal(&c, &d));
        if (!p521_fe_is_zero(&a)) {
            p521_fe_mul(&r, &a, &c);
            CHECK(p521_fe_equal(&r, &p521_fe_one));
        } else {
            CHECK(p521_fe_is_zero(&c));
        }

        /* sqrt & is_square_var consistency (including non-squares: -1 is non-square mod 2^521 - 1) */
        is_sq = p521_fe_is_square_var(&a);
        CHECK(p521_fe_sqrt(&r, &a) == is_sq);
        p521_fe_sqr(&r2, &r);
        if (is_sq) {
            CHECK(p521_fe_equal(&r2, &a));
        } else {
            p521_fe_negate(&c, &a, 1);
            CHECK(p521_fe_equal(&r2, &c));
        }

        /* cmp_var vs byte compare */
        p521_fe_get_bytes(buf, &a);
        p521_fe_get_bytes(buf2, &b);
        {
            int cmp1 = p521_fe_cmp_var(&a, &b);
            int cmp2 = memcmp(buf, buf2, 66);
            CHECK((cmp1 < 0) == (cmp2 < 0));
            CHECK((cmp1 > 0) == (cmp2 > 0));
            CHECK((cmp1 == 0) == (cmp2 == 0));
        }
    }
    /* 1b. High-divstep SafeGCD boundary vector mod p (1054 half-delta / 1138 full-delta divsteps). */
    {
        static const unsigned char hi_divsteps_p[66] = {
            0x00,0x17,0x0b,0x82,0xbd,0x30,0x8d,0xc6,0xee,0x3b,0x93,0x5c,0x55,0xe2,0x0f,0xad,
            0x09,0xbf,0xa8,0xcf,0x45,0xd9,0x56,0x7c,0x7e,0x58,0x81,0x9d,0x0e,0x0c,0x14,0x18,
            0xa4,0x43,0x2d,0x2a,0x82,0x18,0x01,0x07,0x86,0x4f,0x7a,0x32,0x55,0xc6,0x3b,0x3e,
            0x5f,0x19,0x46,0x0b,0x3f,0x64,0xc9,0xe1,0x6c,0xb6,0x51,0x95,0xe9,0x8c,0x63,0xf9,
            0x39,0x62
        };
        p521_fe x, ix_ct, ix_var, prod;
        CHECK(p521_fe_set_bytes_limit(&x, hi_divsteps_p));
        p521_fe_inv(&ix_ct, &x);
        p521_fe_inv_var(&ix_var, &x);
        CHECK(p521_fe_equal(&ix_ct, &ix_var));
        p521_fe_mul(&prod, &x, &ix_ct);
        CHECK(p521_fe_equal(&prod, &p521_fe_one));
    }
    printf("  field tests passed.\n");
}

static void run_scalar_tests(void) {
    size_t i;
    int iter;
    unsigned char buf[66];
    p521_scalar a, b, c, d, u, v, w0, w1;

    /* 1. Ground-truth vectors from independent Python reference. */
    for (i = 0; i < sizeof(p521_sc_vecs) / sizeof(p521_sc_vecs[0]); i++) {
        const p521_sc_vec *vec = &p521_sc_vecs[i];
        int ov = -1;
        p521_scalar_set_b66(&a, vec->a, &ov); CHECK(ov == 0);
        p521_scalar_set_b66(&b, vec->b, &ov); CHECK(ov == 0);

        p521_scalar_get_b66(buf, &a);
        CHECK(memcmp(buf, vec->a, 66) == 0);

        p521_scalar_add(&c, &a, &b);
        p521_scalar_get_b66(buf, &c);
        CHECK(memcmp(buf, vec->add, 66) == 0);

        p521_scalar_mul(&c, &a, &b);
        p521_scalar_get_b66(buf, &c);
        CHECK(memcmp(buf, vec->mul, 66) == 0);

        p521_scalar_inverse(&c, &a);
        p521_scalar_inverse_var(&d, &a);
        CHECK(p521_scalar_eq(&c, &d));
        p521_scalar_get_b66(buf, &c);
        CHECK(memcmp(buf, vec->inv, 66) == 0);
    }

    /* 1b. High-divstep SafeGCD boundary vector mod n (1057 half-delta / 1129 full-delta divsteps). */
    {
        static const unsigned char hi_divsteps_n[66] = {
            0x01,0xaa,0x10,0x5f,0x30,0xe4,0xbf,0x66,0xb1,0xe5,0x5f,0xe1,0xc6,0x1d,0xf7,0x57,
            0x1e,0x51,0x15,0x1d,0xbf,0xe2,0x42,0x8d,0x48,0xb2,0xc6,0x00,0xf1,0x29,0xe3,0x96,
            0x77,0xdd,0xcb,0x81,0x65,0xf2,0xe3,0xe9,0x89,0xdc,0x31,0x03,0xe1,0x13,0x93,0x16,
            0x66,0x6a,0xbd,0x4b,0xc8,0x21,0x76,0x27,0xc3,0xd8,0xca,0xbd,0x37,0xf6,0xf9,0x79,
            0x95,0x8e
        };
        int ov = -1;
        p521_scalar x, ix_ct, ix_var, prod;
        p521_scalar_set_b66(&x, hi_divsteps_n, &ov);
        CHECK(ov == 0 && !p521_scalar_is_zero(&x));
        p521_scalar_inverse(&ix_ct, &x);
        p521_scalar_inverse_var(&ix_var, &x);
        CHECK(p521_scalar_eq(&ix_ct, &ix_var));
        p521_scalar_mul(&prod, &x, &ix_ct);
        CHECK(p521_scalar_is_one(&prod));
    }

    /* 2. Boundary checks: n, n-1, 0, 2^521, 0xff^66. */
    {
        int ov = 0;
        p521_scalar n_minus_1;
        p521_scalar_negate(&n_minus_1, &p521_scalar_one);
        p521_scalar_get_b66(buf, &n_minus_1);
        CHECK(p521_scalar_set_b66_seckey(&a, buf) == 1);
        CHECK(p521_scalar_is_high(&a) == 1);
        /* Increment buf to exact n -> overflow == 1, reduced to 0. */
        buf[65] += 1;
        p521_scalar_set_b66(&a, buf, &ov);
        CHECK(ov == 1 && p521_scalar_is_zero(&a));
        CHECK(p521_scalar_set_b66_seckey(&a, buf) == 0);

        /* n + 1 -> overflow == 1, reduced to 1 (both set_b66 and set_b66_wide). */
        buf[65] += 1;
        p521_scalar_set_b66(&a, buf, &ov);
        CHECK(ov == 1 && p521_scalar_is_one(&a));
        p521_scalar_set_b66_wide(&b, buf);
        CHECK(p521_scalar_is_one(&b));

        /* 2^521 = n + nc -> set_b66_wide(2^521) == (2^521 - n) mod n; also 2^521 = 2 * 2^520. */
        memset(buf, 0, 66);
        buf[0] = 0x02;
        p521_scalar_set_b66_wide(&a, buf);
        p521_scalar_set_int(&b, 0);
        p521_scalar_cadd_bit(&b, 520, 1);
        p521_scalar_add(&c, &b, &b);
        CHECK(p521_scalar_eq(&a, &c));

        /* 0xff^66 = 2^528 - 1 == 128*(2^521 mod n) - 1 (mod n). */
        memset(buf, 0xff, 66);
        p521_scalar_set_b66(&a, buf, &ov);
        CHECK(ov == 1);
        CHECK(p521_scalar_set_b66_seckey(&d, buf) == 0);
        p521_scalar_set_b66_wide(&b, buf);
        {
            p521_scalar s128, prod;
            p521_scalar_set_int(&s128, 128);
            p521_scalar_mul(&prod, &c, &s128);
            p521_scalar_add(&prod, &prod, &n_minus_1);
            CHECK(p521_scalar_eq(&b, &prod));
        }

        /* scalar_cadd_bit and scalar_shr_int exact checks. */
        {
            p521_scalar x, y;
            unsigned int lo;
            p521_scalar_set_int(&x, 0);
            p521_scalar_cadd_bit(&x, 0, 1);
            p521_scalar_cadd_bit(&x, 7, 1);
            p521_scalar_cadd_bit(&x, 70, 0); /* flag == 0: no-op */
            p521_scalar_cadd_bit(&x, 70, 1);
            y = x;
            lo = p521_scalar_shr_int(&y, 8);
            CHECK(lo == 129U); /* 1 + 128 */
            p521_scalar_set_int(&c, 0);
            p521_scalar_cadd_bit(&c, 62, 1);
            CHECK(p521_scalar_eq(&y, &c));
        }

        /* Zero rejected by seckey */
        memset(buf, 0, 66);
        CHECK(p521_scalar_set_b66_seckey(&a, buf) == 0);

        /* Half-order boundary: HALF_N is NOT high; HALF_N + 1 IS high. */
        p521_scalar_half(&a, &n_minus_1); /* (n - 1) / 2 */
        CHECK(p521_scalar_is_high(&a) == 0);
        p521_scalar_add(&b, &a, &p521_scalar_one);
        CHECK(p521_scalar_is_high(&b) == 1);
    }

    /* 3. Randomized scalar arithmetic + 2D Antipa Half-GCD + split_g tests! */
    for (iter = 0; iter < 8 * g_count; iter++) {
        int u_neg = 0;
        p521_scalar lhs, rhs, pow261;

        random_scalar_order_test(&a);
        random_scalar_order_test(&b);

        /* mul, inv, add, negate, half */
        p521_scalar_inverse(&c, &a);
        p521_scalar_inverse_var(&d, &a);
        CHECK(p521_scalar_eq(&c, &d));
        p521_scalar_mul(&d, &a, &c);
        CHECK(p521_scalar_is_one(&d));

        p521_scalar_half(&c, &a);
        p521_scalar_add(&d, &c, &c);
        CHECK(p521_scalar_eq(&a, &d));

        /* 2D Antipa Half-GCD MUST succeed on EVERY nonzero scalar! */
        CHECK(p521_scalar_half_gcd(&u, &u_neg, &v, &a) == 1);
        CHECK(!p521_scalar_is_zero(&v));
        /* Strict < 2^261 bounds on BOTH u and v! */
        CHECK(u.d[4] < 0x20ULL && u.d[5] == 0 && u.d[6] == 0 && u.d[7] == 0 && u.d[8] == 0);
        CHECK(v.d[4] < 0x20ULL && v.d[5] == 0 && v.d[6] == 0 && v.d[7] == 0 && v.d[8] == 0);
        p521_scalar_mul(&lhs, &v, &a);
        rhs = u;
        if (u_neg) p521_scalar_negate(&rhs, &rhs);
        CHECK(p521_scalar_eq(&lhs, &rhs));

        /* split_g: w0 + w1 * 2^261 == a */
        p521_scalar_split_g(&w0, &w1, &a);
        CHECK(w0.d[4] < 0x20ULL && w0.d[5] == 0 && w0.d[6] == 0 && w0.d[7] == 0 && w0.d[8] == 0);
        CHECK(w1.d[4] < 0x10ULL && w1.d[5] == 0 && w1.d[6] == 0 && w1.d[7] == 0 && w1.d[8] == 0);
        p521_scalar_set_int(&pow261, 0);
        p521_scalar_cadd_bit(&pow261, 261, 1);
        p521_scalar_mul(&c, &w1, &pow261);
        p521_scalar_add(&d, &w0, &c);
        CHECK(p521_scalar_eq(&d, &a));
    }

    /* 4. Adversarial Half-GCD inputs: 1, 2, n-1, n-2, 2^261-1, 2^261, 2^261+1, 2^520, Fibonacci-like ratios. */
    {
        p521_scalar edges[12];
        int k;
        p521_scalar_set_int(&edges[0], 1);
        p521_scalar_set_int(&edges[1], 2);
        p521_scalar_negate(&edges[2], &edges[0]); /* n - 1 */
        p521_scalar_negate(&edges[3], &edges[1]); /* n - 2 */
        p521_scalar_set_int(&edges[4], 0); p521_scalar_cadd_bit(&edges[4], 261, 1); /* 2^261 */
        p521_scalar_add(&edges[5], &edges[4], &edges[2]); /* 2^261 - 1 */
        p521_scalar_add(&edges[6], &edges[4], &edges[0]); /* 2^261 + 1 */
        p521_scalar_set_int(&edges[7], 0); p521_scalar_cadd_bit(&edges[7], 520, 1); /* 2^520 */
        p521_scalar_set_int(&edges[8], 0); p521_scalar_cadd_bit(&edges[8], 260, 1); /* 2^260 */
        p521_scalar_inverse(&edges[9], &edges[5]); /* inverse of 2^261 - 1 */
        /* Fibonacci-like worst-case Euclidean quotients (F_370 / F_371 mod n) */
        {
            p521_scalar fa, fb, fn;
            int fi;
            p521_scalar_set_int(&fa, 1);
            p521_scalar_set_int(&fb, 1);
            for (fi = 0; fi < 370; fi++) {
                p521_scalar_add(&fn, &fa, &fb);
                fa = fb;
                fb = fn;
            }
            edges[10] = fa;
            p521_scalar_inverse(&fn, &fb);
            p521_scalar_mul(&edges[11], &fa, &fn);
        }
        for (k = 0; k < 12; k++) {
            int u_neg = 0;
            p521_scalar lhs, rhs;
            CHECK(p521_scalar_half_gcd(&u, &u_neg, &v, &edges[k]) == 1);
            CHECK(!p521_scalar_is_zero(&v));
            CHECK(u.d[4] < 0x20ULL && u.d[5] == 0 && u.d[6] == 0 && u.d[7] == 0 && u.d[8] == 0);
            CHECK(v.d[4] < 0x20ULL && v.d[5] == 0 && v.d[6] == 0 && v.d[7] == 0 && v.d[8] == 0);
            p521_scalar_mul(&lhs, &v, &edges[k]);
            rhs = u;
            if (u_neg) p521_scalar_negate(&rhs, &rhs);
            CHECK(p521_scalar_eq(&lhs, &rhs));
        }
    }
    printf("  scalar & 2D Antipa Half-GCD tests passed.\n");
}

static void gej_mul_simple(p521_gej *r, const p521_ge *p, const p521_scalar *k) {
    int bit;
    p521_gej_set_infinity(r);
    for (bit = 520; bit >= 0; bit--) {
        p521_gej_double_var(r, r, NULL);
        if (p521_scalar_get_bits_var(k, (unsigned int)bit, 1)) {
            p521_gej_add_ge_var(r, r, p, NULL);
        }
    }
}

static void run_group_tests(void) {
    size_t i;
    int iter;
    p521_ge g = p521_ge_const_g;
    p521_gej gj, r1, r2, infj;
    p521_ge p1, p2, p3, inf;
    unsigned char buf[132];

    CHECK(p521_ge_is_valid_var(&g));
    p521_ge_set_infinity(&inf);
    p521_gej_set_infinity(&infj);
    p521_gej_set_ge(&gj, &g);

    /* 1. Ground-truth k * G vectors from independent Python reference. */
    for (i = 0; i < sizeof(p521_ge_vecs) / sizeof(p521_ge_vecs[0]); i++) {
        p521_scalar k;
        p521_fe ex, ey;
        p521_ge got, want;
        int ov = 0;
        p521_scalar_set_b66(&k, p521_ge_vecs[i].k, &ov); CHECK(ov == 0);
        CHECK(p521_fe_set_bytes_limit(&ex, p521_ge_vecs[i].x));
        CHECK(p521_fe_set_bytes_limit(&ey, p521_ge_vecs[i].y));
        p521_ge_set_xy(&want, &ex, &ey);

        gej_mul_simple(&r1, &g, &k);
        p521_ge_set_gej_var(&got, &r1);
        CHECK(p521_ge_is_valid_var(&got));
        CHECK(p521_ge_eq_var(&got, &want));
    }

    /* 2. Special P-521 x = 0 valid curve point: P0 = (0, sqrt(b)_even). */
    {
        p521_fe zero, y0, ex, ey;
        p521_ge p0, p0_2, p0_g, want;
        p521_gej p0j, t1, t2;

        p521_fe_set_int(&zero, 0);
        CHECK(p521_ge_x_on_curve_var(&zero) == 1);
        CHECK(p521_ge_set_xo_var(&p0, &zero, 0) == 1);
        CHECK(p521_ge_is_valid_var(&p0));
        /* 2-way sqrt and 2-way ge_set_xo_2way_var edge cases (QR/NQR, zero, x=0, odd/even). */
        {
            p521_fe neg1, sq_r0, sq_r1, sq_ref, tmp_r, bad_x;
            p521_ge q0, q1;
            p521_ge g_cp = p521_ge_const_g;
            p521_fe_negate(&neg1, &p521_fe_one, 1);
            p521_fe_normalize_var(&neg1);
            CHECK(p521_fe_sqrt_2way(&sq_r0, &sq_r1, &p521_fe_one, &zero) == 1);
            CHECK(p521_fe_sqrt(&sq_ref, &p521_fe_one) == 1 && p521_fe_equal(&sq_r0, &sq_ref));
            CHECK(p521_fe_normalizes_to_zero_var(&sq_r1));
            CHECK(p521_fe_sqrt_2way(&sq_r0, &sq_r1, &zero, &p521_fe_one) == 1);
            CHECK(p521_fe_normalizes_to_zero_var(&sq_r0) && p521_fe_equal(&sq_r1, &sq_ref));
            CHECK(p521_fe_sqrt_2way(&sq_r0, &sq_r1, &neg1, &p521_fe_one) == 0);
            CHECK(p521_fe_sqrt_2way(&sq_r0, &sq_r1, &p521_fe_one, &neg1) == 0);
            CHECK(p521_fe_sqrt_2way(&sq_r0, &sq_r1, &neg1, &neg1) == 0);
            p521_fe_sqr(&tmp_r, &p0.y);
            CHECK(p521_fe_sqrt_2way(&sq_r0, &sq_r1, &tmp_r, &p521_fe_one) == 1);
            CHECK(p521_fe_sqrt(&sq_ref, &tmp_r) == 1 && p521_fe_equal(&sq_r0, &sq_ref));

            p521_fe_set_int(&bad_x, 3); /* off-curve x = 3 */
            p521_fe_normalize_var(&g_cp.y);
            {
                int o0, o1;
                p521_ge neg_p0, neg_g;
                p521_ge_neg(&neg_p0, &p0);
                p521_ge_neg(&neg_g, &g_cp);
                for (o0 = 0; o0 <= 1; o0++) {
                    for (o1 = 0; o1 <= 1; o1++) {
                        int g_odd = p521_fe_is_odd(&g_cp.y);
                        CHECK(p521_ge_set_xo_2way_var(&q0, &q1, &zero, o0, &g_cp.x, o1) == 1);
                        CHECK(p521_ge_eq_var(&q0, o0 ? &neg_p0 : &p0));
                        CHECK(p521_ge_eq_var(&q1, (o1 == g_odd) ? &g_cp : &neg_g));
                    }
                }
            }
            CHECK(p521_ge_set_xo_2way_var(&q0, &q1, &bad_x, 0, &g_cp.x, 0) == 0);
            CHECK(p521_ge_set_xo_2way_var(&q0, &q1, &zero, 0, &bad_x, 0) == 0);
        }
        CHECK(p521_fe_set_bytes_limit(&y0, p521_x0_y));
        CHECK(p521_fe_equal(&p0.y, &y0));

        /* Round-trip ge_to_bytes_ext / ge_from_bytes_ext for BOTH P0 (x=0!) and infinity! */
        p521_ge_to_bytes_ext(buf, &p0);
        CHECK(p521_ge_from_bytes_ext(&p1, buf) == 1);
        CHECK(!p1.infinity && p521_ge_eq_var(&p1, &p0));

        p521_ge_to_bytes_ext(buf, &inf);
        CHECK(p521_ge_from_bytes_ext(&p1, buf) == 1);
        CHECK(p1.infinity == 1);

        /* Non-canonical x = p (all 521 bits set) must return 0 cleanly even under -DVERIFY. */
        memset(buf, 0xff, sizeof(buf));
        buf[0] = 0x01;
        buf[66] = 0x00;
        CHECK(p521_ge_from_bytes(&p1, buf) == 0 && p1.infinity == 1);
        CHECK(p521_ge_from_bytes_ext(&p1, buf) == 0 && p1.infinity == 1);

        /* 2 * P0 via double AND CT add_ge */
        p521_gej_set_ge(&p0j, &p0);
        p521_gej_double(&t1, &p0j);
        p521_gej_add_ge(&t2, &p0j, &p0);
        CHECK(p521_gej_eq_var(&t1, &t2));
        p521_ge_set_gej_var(&p0_2, &t1);
        CHECK(p521_fe_set_bytes_limit(&ex, p521_x0_2x));
        CHECK(p521_fe_set_bytes_limit(&ey, p521_x0_2y));
        p521_ge_set_xy(&want, &ex, &ey);
        CHECK(p521_ge_eq_var(&p0_2, &want));

        /* P0 + G via add_ge and add_ge_var */
        p521_gej_add_ge(&t1, &p0j, &g);
        p521_gej_add_ge_var(&t2, &p0j, &g, NULL);
        CHECK(p521_gej_eq_var(&t1, &t2));
        p521_ge_set_gej_var(&p0_g, &t1);
        CHECK(p521_fe_set_bytes_limit(&ex, p521_x0_gx));
        CHECK(p521_fe_set_bytes_limit(&ey, p521_x0_gy));
        p521_ge_set_xy(&want, &ex, &ey);
        CHECK(p521_ge_eq_var(&p0_g, &want));
    }

    /* 3. Degenerate Brier-Joye pair (P1.x != P2.x, P1.y == -P2.y) in CT gej_add_ge! */
    {
        p521_fe x1, y1, x2, y2, x3, y3, z;
        p521_gej p1j;
        CHECK(p521_fe_set_bytes_limit(&x1, p521_deg_p1x));
        CHECK(p521_fe_set_bytes_limit(&y1, p521_deg_p1y));
        CHECK(p521_fe_set_bytes_limit(&x2, p521_deg_p2x));
        CHECK(p521_fe_set_bytes_limit(&y2, p521_deg_p2y));
        CHECK(p521_fe_set_bytes_limit(&x3, p521_deg_p3x));
        CHECK(p521_fe_set_bytes_limit(&y3, p521_deg_p3y));
        p521_ge_set_xy(&p1, &x1, &y1);
        p521_ge_set_xy(&p2, &x2, &y2);
        p521_ge_set_xy(&p3, &x3, &y3);
        CHECK(p521_ge_is_valid_var(&p1) && p521_ge_is_valid_var(&p2) && p521_ge_is_valid_var(&p3));

        /* Test with Z = 1 AND with random rescaled Z! */
        p521_gej_set_ge(&p1j, &p1);
        p521_gej_add_ge(&r1, &p1j, &p2);
        p521_ge_set_gej(&p1, &r1);
        CHECK(p521_ge_eq_var(&p1, &p3));

        /* Also exercise p521_gej_add_ct degenerate branch (x1 != x2, y1 == -y2) with random Zs. */
        {
            p521_gej p2j, rct;
            p521_fe z2;
            p521_gej_set_ge(&p2j, &p2);
            p521_gej_add_ct(&rct, &p1j, &p2j);
            p521_ge_set_gej_var(&p1, &rct);
            CHECK(p521_ge_eq_var(&p1, &p3));
            random_fe_non_zero(&z);
            random_fe_non_zero(&z2);
            p521_gej_rescale(&p1j, &z);
            p521_gej_rescale(&p2j, &z2);
            p521_gej_add_ct(&rct, &p1j, &p2j);
            p521_ge_set_gej_var(&p1, &rct);
            CHECK(p521_ge_eq_var(&p1, &p3));
        }

        p521_gej_add_ge(&r1, &p1j, &p2);
        p521_gej_add_ge_var(&r2, &p1j, &p2, NULL);
        CHECK(p521_gej_eq_var(&r1, &r2));
        p521_ge_set_gej(&p1, &r1);
        CHECK(p521_ge_eq_var(&p1, &p3));
    }

    /* 4. Randomized CT gej_add_ge vs gej_add_ge_var vs gej_add_var vs gej_add_zinv_var,
     *    plus P+P, P+(-P), O+P, r==a in-place double, and rzr Z-ratio verification. */
    {
        p521_gej acc = gj;
        for (iter = 0; iter < 2 * g_count; iter++) {
            p521_fe z, zinv, rzr, zcheck;
            p521_ge a_aff, neg_a;
            p521_gej aj, bj, res_ct, res_var, res_jj, res_zinv;

            /* Build two distinct points with nontrivial Z */
            aj = acc;
            p521_gej_double(&acc, &acc);
            p521_gej_add_ge(&acc, &acc, &g);
            p521_ge_set_gej_var(&a_aff, &acc);

            random_fe_non_zero(&z);
            p521_gej_rescale(&aj, &z);
            p521_gej_set_ge(&bj, &a_aff);
            random_fe_non_zero(&z);
            p521_gej_rescale(&bj, &z);

            /* P + Q */
            p521_gej_add_ge(&res_ct, &aj, &a_aff);
            p521_gej_add_ge_var(&res_var, &aj, &a_aff, &rzr);
            p521_gej_add_var(&res_jj, &aj, &bj, NULL);
            CHECK(p521_gej_eq_var(&res_ct, &res_var));
            CHECK(p521_gej_eq_var(&res_ct, &res_jj));
            if (!res_var.infinity) {
                p521_fe_mul(&zcheck, &aj.z, &rzr);
                CHECK(p521_fe_equal(&zcheck, &res_var.z));
            }

            /* add_zinv_var with random scale */
            random_fe_non_zero(&z);
            p521_fe_inv_var(&zinv, &z);
            {
                p521_ge scaled;
                p521_ge_set_ge_zinv(&scaled, &a_aff, &z);
                /* scaled has affine = a_aff * (z^2, z^3) -> passing zinv recovers a_aff! */
                p521_gej_add_zinv_var(&res_zinv, &aj, &scaled, &zinv);
                CHECK(p521_gej_eq_var(&res_zinv, &res_var));
            }

            /* P + P (doubling via add_ge, add_ge_var, double, in-place double) */
            p521_ge_set_gej_var(&p1, &aj);
            random_fe_non_zero(&z);
            p521_gej_rescale(&aj, &z);
            p521_gej_add_ge(&res_ct, &aj, &p1);
            p521_gej_add_ge_var(&res_var, &aj, &p1, &rzr);
            p521_gej_double(&res_jj, &aj);
            CHECK(p521_gej_eq_var(&res_ct, &res_jj));
            CHECK(p521_gej_eq_var(&res_var, &res_jj));
            p521_fe_mul(&zcheck, &aj.z, &rzr);
            CHECK(p521_fe_equal(&zcheck, &res_var.z));
            res_var = aj;
            p521_gej_double(&res_var, &res_var); /* in-place aliasing */
            CHECK(p521_gej_eq_var(&res_var, &res_jj));

            /* P + (-P) == O */
            p521_ge_neg(&neg_a, &p1);
            p521_gej_add_ge(&res_ct, &aj, &neg_a);
            p521_gej_add_ge_var(&res_var, &aj, &neg_a, &rzr);
            CHECK(p521_gej_is_infinity(&res_ct));
            CHECK(p521_gej_is_infinity(&res_var));

            /* O + P == P */
            p521_gej_add_ge(&res_ct, &infj, &p1);
            p521_ge_set_gej_var(&p2, &res_ct);
            CHECK(p521_ge_eq_var(&p2, &p1));

            /* Unified CT Jacobian-Jacobian addition: P+Q, P+P, P+(-P), O+Q, P+O, O+O, aliasing */
            p521_gej_add_ct(&res_ct, &aj, &bj);
            p521_gej_add_var(&res_var, &aj, &bj, NULL);
            CHECK(p521_gej_eq_var(&res_ct, &res_var));
            res_jj = aj;
            p521_gej_add_ct(&res_jj, &res_jj, &bj); /* r == a */
            CHECK(p521_gej_eq_var(&res_jj, &res_var));
            res_jj = bj;
            p521_gej_add_ct(&res_jj, &aj, &res_jj); /* r == b */
            CHECK(p521_gej_eq_var(&res_jj, &res_var));
            p521_gej_add_ct(&res_ct, &aj, &aj); /* P + P */
            p521_gej_double(&res_jj, &aj);
            CHECK(p521_gej_eq_var(&res_ct, &res_jj));
            res_jj = aj;
            p521_gej_add_ct(&res_jj, &res_jj, &res_jj); /* r == a == b */
            CHECK(p521_gej_eq_var(&res_jj, &res_ct));
            p521_gej_set_ge(&bj, &neg_a);
            random_fe_non_zero(&z);
            p521_gej_rescale(&bj, &z);
            p521_gej_add_ct(&res_ct, &aj, &bj); /* P + (-P) == O */
            CHECK(p521_gej_is_infinity(&res_ct));
            p521_gej_add_ct(&res_ct, &infj, &aj); /* O + P == P */
            CHECK(p521_gej_eq_var(&res_ct, &aj));
            p521_gej_add_ct(&res_ct, &aj, &infj); /* P + O == P */
            CHECK(p521_gej_eq_var(&res_ct, &aj));
            p521_gej_add_ct(&res_ct, &infj, &infj); /* O + O == O */
            CHECK(p521_gej_is_infinity(&res_ct));
        }
    }

    /* 5. Tangent-coordinate repeated doubling (count = 0..10, including G, -G, O, random Z). */
    {
        p521_ge neg_g;
        p521_ge_neg(&neg_g, &g);
        for (iter = 0; iter < 16; iter++) {
            p521_gej base, ref, got;
            p521_fe z;
            int count, s;
            if (iter == 0) {
                p521_gej_set_ge(&base, &g);
            } else if (iter == 1) {
                p521_gej_set_ge(&base, &neg_g);
            } else if (iter == 2) {
                base = infj;
            } else {
                p521_gej_set_ge(&base, &g);
                for (s = 0; s < iter; s++) {
                    p521_gej_double(&base, &base);
                    p521_gej_add_ge(&base, &base, &g);
                }
                random_fe_non_zero(&z);
                p521_gej_rescale(&base, &z);
            }
            for (count = 0; count <= 10; count++) {
                ref = base;
                for (s = 0; s < count; s++) {
                    p521_gej_double(&ref, &ref);
                }
                got = base;
                p521_gej_tangent_double_n(&got, count);
                CHECK(p521_gej_eq_var(&got, &ref));
            }
        }
    }

    /* 6. 11-point common-denominator symmetric addition tree vs reference loop
     *    (with random nonzero projective blind and max-magnitude inputs under VERIFY). */
    {
        p521_ge pts[11];
        p521_gej ref, got, cur;
        p521_fe z_blind;
        int k;
        p521_gej_set_ge(&cur, &g);
        for (iter = 0; iter < 16; iter++) {
            p521_gej_set_infinity(&ref);
            for (k = 0; k < 11; k++) {
                p521_gej_double(&cur, &cur);
                p521_gej_add_ge(&cur, &cur, &g);
                p521_ge_set_gej_var(&pts[k], &cur);
                if (((iter >> (k & 3)) & 1) != 0) {
                    p521_ge_neg(&pts[k], &pts[k]);
                }
                p521_gej_add_ge_var(&ref, &ref, &pts[k], NULL);
            }
            if (iter == 0) {
                z_blind = p521_fe_one;
            } else {
                random_fe_non_zero(&z_blind);
            }
            if (iter == 1) {
                /* Exercise max-magnitude inputs (x mag 4, y mag 3) via 0 == 2*p mod p. */
                for (k = 0; k < 11; k++) {
                    p521_fe zmag;
                    p521_fe_normalize_weak(&pts[k].x);
                    p521_fe_normalize_weak(&pts[k].y);
                    p521_fe_get_bounds(&zmag, 1);
                    p521_fe_add(&pts[k].x, &zmag);
                    p521_fe_add(&pts[k].x, &zmag);
                    p521_fe_add(&pts[k].x, &zmag);
                    p521_fe_add(&pts[k].y, &zmag);
                    p521_fe_add(&pts[k].y, &zmag);
                }
            }
            p521_ge_sum_tree11(&got, pts, &z_blind);
            CHECK(p521_gej_eq_var(&got, &ref));
        }
    }
    printf("  group (a = -3, x = 0, degenerate Brier-Joye, tangent dbl, tree11) tests passed.\n");
}

static void run_chacha20_tests(void) {
    /* RFC 8439 Section 2.3.2 ChaCha20 block test vector. */
    static const unsigned char key[32] = {
        0x00,0x01,0x02,0x03,0x04,0x05,0x06,0x07,0x08,0x09,0x0a,0x0b,0x0c,0x0d,0x0e,0x0f,
        0x10,0x11,0x12,0x13,0x14,0x15,0x16,0x17,0x18,0x19,0x1a,0x1b,0x1c,0x1d,0x1e,0x1f
    };
    static const unsigned char nonce[12] = {
        0x00,0x00,0x00,0x09,0x00,0x00,0x00,0x4a,0x00,0x00,0x00,0x00
    };
    static const unsigned char expected[64] = {
        0x10,0xf1,0xe7,0xe4,0xd1,0x3b,0x59,0x15,0x50,0x0f,0xdd,0x1f,0xa3,0x20,0x71,0xc4,
        0xc7,0xd1,0xf4,0xc7,0x33,0xc0,0x68,0x03,0x04,0x22,0xaa,0x9a,0xc3,0xd4,0x6c,0x4e,
        0xd2,0x82,0x64,0x46,0x07,0x9f,0xaa,0x09,0x14,0xc2,0xd7,0x05,0xd9,0x8b,0x02,0xa2,
        0xb5,0x12,0x9c,0xd1,0xde,0x16,0x4e,0xb9,0xcb,0xd0,0x83,0xe8,0xa2,0x50,0x3c,0x4e
    };
    unsigned char out[64];
    p521_chacha20_block(out, key, 1U, nonce);
    CHECK(memcmp(out, expected, 64) == 0);
    printf("  chacha20 (RFC 8439 2.3.2 KAT) tests passed.\n");
}

int main(int argc, char **argv) {
    unsigned char seed[16] = { 0x52, 0x10, 0xca, 0xfe, 0xba, 0xbe, 0x13, 0x37,
                               0x01, 0x23, 0x45, 0x67, 0x89, 0xab, 0xcd, 0xef };
    if (argc > 1) {
        g_count = atoi(argv[1]);
        if (g_count < 1) g_count = 1;
    }
    p521_testrand_seed(seed);
    printf("Running libsecp521r1 core arithmetic tests (count=%d)...\n", g_count);
    run_field_tests();
    run_scalar_tests();
    run_group_tests();
    run_chacha20_tests();
    printf("ALL CORE ARITHMETIC TESTS PASSED.\n");
    return 0;
}

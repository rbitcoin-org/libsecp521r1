/***********************************************************************
 * Copyright (c) 2016 Andrew Poelstra                                  *
 * Copyright (c) 2026 libsecp521r1 contributors                        *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#if defined(EXHAUSTIVE_TEST_ORDER)
#include "tests_exhaustive_order_impl.h"
#else

/* Full-order boundary and exhaustive small-multiple tests for NIST P-521. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define ENABLE_MODULE_ECDH 1
#define ENABLE_MODULE_RECOVERY 1
#define ENABLE_MODULE_EXTRAKEYS 1
#define ENABLE_MODULE_HD 1
#define ENABLE_MODULE_SCHNORRSIG 1
#define ENABLE_MODULE_MUSIG 1
#define ENABLE_MODULE_SILENTPAYMENTS 1
#define ENABLE_MODULE_ELLSQ 1

#include "p521_impl.h"
#include "p521_testrand.h"

static void gej_mul_simple_ex(p521_gej *r, const p521_ge *p, const p521_scalar *k) {
    int bit;
    p521_gej_set_infinity(r);
    for (bit = 520; bit >= 0; bit--) {
        p521_gej_double_var(r, r, NULL);
        if (p521_scalar_get_bits_var(k, (unsigned int)bit, 1)) {
            p521_gej_add_ge_var(r, r, p, NULL);
        }
    }
}

struct ex_multi_data {
    const p521_scalar *scs;
    const p521_ge *pts;
    size_t fail_idx;
};

static int ex_multi_cb(p521_scalar *sc, p521_ge *pt, size_t idx, void *data) {
    const struct ex_multi_data *d = (const struct ex_multi_data *)data;
    if (idx == d->fail_idx) {
        return 0;
    }
    *sc = d->scs[idx];
    *pt = d->pts[idx];
    return 1;
}

static void test_ecmult_multi_scratch(const secp521r1_context *ctx) {
    p521_scalar scs[11], g_sc;
    p521_ge pts[11];
    p521_gej ref, got_null, got_tiny, got_chunk, got_full;
    secp521r1_scratch_space *sc_tiny, *sc_chunk, *sc_full;
    struct ex_multi_data cbdata;
    unsigned char seed[16] = { 0x91, 0x22, 0x33, 0x44, 0x55, 0x66, 0x77, 0x88,
                               0xaa, 0xbb, 0xcc, 0xdd, 0xee, 0xff, 0x10, 0x20 };
    size_t i, fixed_bytes, per_pt, chunk3_size, full_size;
    const size_t counts[5] = { 0, 1, 2, 6, 11 };
    size_t ci;

    p521_testrand_seed(seed);
    for (i = 0; i < 11; i++) {
        p521_gej pj;
        p521_scalar k;
        unsigned char b[66];
        int ov;
        p521_scalar_set_int(&k, (unsigned int)(i + 2));
        p521_ecmult_gen(&ctx->ecmult_gen_ctx, &pj, &k);
        p521_ge_set_gej_var(&pts[i], &pj);
        if (i == 0 || i == 10) {
            /* Small scalars (different wbits lengths). */
            p521_scalar_set_int(&scs[i], (unsigned int)(i * 37 + 5));
        } else {
            /* Full-width 521-bit random scalars; force odd indices to be high (> n/2)
             * to exercise the is_high negation path in p521_ecmult_wnaf_i8. */
            p521_testrand_b66_test(b);
            b[0] &= 0x01;
            p521_scalar_set_b66(&scs[i], b, &ov);
            if (p521_scalar_is_zero(&scs[i])) {
                p521_scalar_set_int(&scs[i], (unsigned int)(i + 7));
            }
            if ((i & 1) && !p521_scalar_is_high(&scs[i])) {
                p521_scalar_negate(&scs[i], &scs[i]);
            } else if (!(i & 1) && p521_scalar_is_high(&scs[i])) {
                p521_scalar_negate(&scs[i], &scs[i]);
            }
        }
    }
    /* Indices 3, 4, 5 form an all-inactive 3-point chunk (zero / infinity / zero). */
    p521_scalar_set_int(&scs[3], 0);
    p521_ge_set_infinity(&pts[4]);
    p521_scalar_set_int(&scs[5], 0);
    /* High full-width generator scalar too. */
    p521_scalar_set_int(&g_sc, 12345U);
    p521_scalar_negate(&g_sc, &g_sc);
    CHECK(p521_scalar_is_high(&g_sc));

    fixed_bytes = (size_t)ECMULT_TABLE_SIZE_A * sizeof(p521_fe);
    per_pt = p521_strauss_per_point_bytes();
    /* Size sc_chunk dynamically so max_chunk == 3 across all P521_WINDOW_A (2..6),
     * forcing 4 chunks for n=11 including one completely inactive chunk [3..5]. */
    chunk3_size = fixed_bytes + 3 * per_pt + P521_STRAUSS_SCRATCH_OBJECTS * 16 + 128;
    full_size = fixed_bytes + 12 * per_pt + P521_STRAUSS_SCRATCH_OBJECTS * 16 + 1024;

    sc_tiny = secp521r1_scratch_space_create(ctx, 256);
    sc_chunk = secp521r1_scratch_space_create(ctx, chunk3_size);
    sc_full = secp521r1_scratch_space_create(ctx, full_size);
    CHECK(sc_tiny != NULL && sc_chunk != NULL && sc_full != NULL);
    CHECK(p521_strauss_max_points(&ctx->error_callback, sc_tiny) < 2);
    CHECK(p521_strauss_max_points(&ctx->error_callback, sc_chunk) == 3);
    CHECK(p521_strauss_max_points(&ctx->error_callback, sc_full) >= 11);

    cbdata.scs = scs;
    cbdata.pts = pts;
    cbdata.fail_idx = (size_t)-1;

    for (ci = 0; ci < 5; ci++) {
        size_t n = counts[ci];
        int with_g;
        for (with_g = 0; with_g <= 1; with_g++) {
            const p521_scalar *gp = with_g ? &g_sc : NULL;
            p521_gej_set_infinity(&ref);
            if (gp != NULL) {
                gej_mul_simple_ex(&ref, &p521_ge_const_g, gp);
            }
            for (i = 0; i < n; i++) {
                if (!p521_scalar_is_zero(&scs[i]) && !pts[i].infinity) {
                    p521_gej term;
                    gej_mul_simple_ex(&term, &pts[i], &scs[i]);
                    p521_gej_add_var(&ref, &ref, &term, NULL);
                }
            }
            CHECK(p521_ecmult_multi_var(&ctx->error_callback, NULL, &got_null, gp, ex_multi_cb, &cbdata, n) == 1);
            CHECK(p521_ecmult_multi_var(&ctx->error_callback, sc_tiny, &got_tiny, gp, ex_multi_cb, &cbdata, n) == 1);
            CHECK(p521_ecmult_multi_var(&ctx->error_callback, sc_chunk, &got_chunk, gp, ex_multi_cb, &cbdata, n) == 1);
            CHECK(p521_ecmult_multi_var(&ctx->error_callback, sc_full, &got_full, gp, ex_multi_cb, &cbdata, n) == 1);
            CHECK(p521_gej_eq_var(&got_null, &ref));
            CHECK(p521_gej_eq_var(&got_tiny, &ref));
            CHECK(p521_gej_eq_var(&got_chunk, &ref));
            CHECK(p521_gej_eq_var(&got_full, &ref));
        }
    }

    /* Callback failure must return 0 and restore scratch checkpoint cleanly on all paths. */
    {
        size_t max_tiny_before = secp256k1_scratch_max_allocation(&ctx->error_callback, sc_tiny, 0);
        size_t max_chunk_before = secp256k1_scratch_max_allocation(&ctx->error_callback, sc_chunk, 0);
        size_t max_full_before = secp256k1_scratch_max_allocation(&ctx->error_callback, sc_full, 0);
        cbdata.fail_idx = 4;
        CHECK(p521_ecmult_multi_var(&ctx->error_callback, NULL, &got_null, &g_sc, ex_multi_cb, &cbdata, 11) == 0);
        CHECK(p521_ecmult_multi_var(&ctx->error_callback, sc_tiny, &got_tiny, &g_sc, ex_multi_cb, &cbdata, 11) == 0);
        CHECK(p521_ecmult_multi_var(&ctx->error_callback, sc_chunk, &got_chunk, &g_sc, ex_multi_cb, &cbdata, 11) == 0);
        CHECK(p521_ecmult_multi_var(&ctx->error_callback, sc_full, &got_full, &g_sc, ex_multi_cb, &cbdata, 11) == 0);
        CHECK(secp256k1_scratch_max_allocation(&ctx->error_callback, sc_tiny, 0) == max_tiny_before);
        CHECK(secp256k1_scratch_max_allocation(&ctx->error_callback, sc_chunk, 0) == max_chunk_before);
        CHECK(secp256k1_scratch_max_allocation(&ctx->error_callback, sc_full, 0) == max_full_before);
    }

    /* Test split-G folding when ALL points in chunk 0 are inactive (zero/inf/zero). */
    {
        p521_scalar sc_inact[4];
        p521_ge pt_inact[4];
        p521_gej got_inact, ref_inact;
        struct ex_multi_data cb_inact;
        p521_scalar_set_int(&sc_inact[0], 0);
        p521_scalar_set_int(&sc_inact[1], 1);
        p521_ge_set_infinity(&pt_inact[1]);
        p521_scalar_set_int(&sc_inact[2], 0);
        sc_inact[3] = scs[1];
        pt_inact[0] = pts[0];
        pt_inact[2] = pts[2];
        pt_inact[3] = pts[1];
        cb_inact.scs = sc_inact;
        cb_inact.pts = pt_inact;
        cb_inact.fail_idx = (size_t)-1;
        gej_mul_simple_ex(&ref_inact, &p521_ge_const_g, &g_sc);
        {
            p521_gej term;
            gej_mul_simple_ex(&term, &pt_inact[3], &sc_inact[3]);
            p521_gej_add_var(&ref_inact, &ref_inact, &term, NULL);
        }
        CHECK(p521_ecmult_multi_var(&ctx->error_callback, sc_chunk, &got_inact, &g_sc, ex_multi_cb, &cb_inact, 4) == 1);
        CHECK(p521_gej_eq_var(&got_inact, &ref_inact));
    }

    /* Test bip-schnorr-secp521r1 BatchVerify: odd max_chunk == 5 (straddles (R, P) pair across chunks)
     * plus exact seed and a_1..a_5 KATs computed independently from the bip-schnorr-secp521r1
     * SHA-256 + RFC 8439 ChaCha20 BatchVerify specification. */
    {
        unsigned char sigs[6][131], msgs[6][5];
        secp521r1_pubkey pks[6];
        const unsigned char *sig_p[6], *msg_p[6];
        size_t msg_l[6];
        const secp521r1_pubkey *pk_p[6];
        size_t chunk5_size = fixed_bytes + 5 * per_pt + P521_STRAUSS_SCRATCH_OBJECTS * 16 + 128;
        secp521r1_scratch_space *sc5 = secp521r1_scratch_space_create(ctx, chunk5_size);
        static const unsigned char want_seed[32] = {
            0x88,0x6d,0xdb,0xe5,0x6c,0x00,0x9c,0x45,0xb7,0xe1,0x05,0x5a,0x60,0x02,0x5f,0x48,
            0x9c,0x7e,0x32,0xd3,0xdf,0x2a,0x7d,0x05,0x2d,0x5b,0xac,0x07,0x02,0xd7,0x4c,0xf9
        };
        static const unsigned char want_a[5][16] = {
            { 0x6a,0x5c,0x19,0x50,0xea,0x9a,0x19,0x24,0xaf,0xfa,0x1a,0xe7,0x91,0x90,0x3f,0xa8 },
            { 0x17,0xe0,0x12,0x48,0xcf,0xcf,0x35,0xc8,0x4b,0xc3,0x27,0x1e,0xc5,0xa5,0x41,0xf6 },
            { 0xe6,0x25,0x33,0x56,0xc5,0x5c,0xf0,0x98,0x75,0x01,0x71,0x58,0xef,0x62,0xa5,0x8a },
            { 0x90,0xad,0xbd,0x0f,0xec,0x6b,0xa9,0xe2,0x9b,0x85,0x2f,0xf4,0x2b,0xdc,0xe6,0x2a },
            { 0x59,0xee,0x43,0x43,0x33,0xd7,0x7e,0x35,0x97,0x3f,0xe8,0x87,0xce,0x01,0x60,0x16 }
        };
        secp256k1_sha256 sha;
        unsigned char seed32[32], aux0[32];
        p521_schnorrsig_batch_data bd;
        size_t k;

        CHECK(sc5 != NULL);
        CHECK(p521_strauss_max_points(&ctx->error_callback, sc5) == 5);
        memset(aux0, 0, sizeof(aux0));
        secp256k1_sha256_initialize(&sha);
        for (k = 0; k < 6; k++) {
            unsigned char sk[66], pk66[66], len_be[8];
            secp521r1_keypair kp;
            size_t l66 = 66;
            memset(sk, 0, 66);
            sk[65] = (unsigned char)(k + 1);
            memset(msgs[k], (int)k, k);
            CHECK(secp521r1_keypair_create(ctx, &kp, sk) == 1);
            CHECK(secp521r1_keypair_pub(ctx, &pks[k], &kp) == 1);
            CHECK(secp521r1_ec_pubkey_serialize(ctx, pk66, &l66, &pks[k], SECP521R1_EC_PACKED) == 1);
            CHECK(secp521r1_schnorrsig_sign(ctx, sigs[k], k ? msgs[k] : NULL, k, &kp, aux0) == 1);
            secp256k1_write_be64(len_be, (uint64_t)k);
            secp256k1_sha256_write(&ctx->hash_ctx, &sha, pk66, 66);
            secp256k1_sha256_write(&ctx->hash_ctx, &sha, sigs[k], 131);
            secp256k1_sha256_write(&ctx->hash_ctx, &sha, len_be, 8);
            if (k > 0) secp256k1_sha256_write(&ctx->hash_ctx, &sha, msgs[k], k);
            sig_p[k] = sigs[k];
            msg_p[k] = k ? msgs[k] : NULL;
            msg_l[k] = k;
            pk_p[k] = &pks[k];
        }
        secp256k1_sha256_finalize(&ctx->hash_ctx, &sha, seed32);
        CHECK(memcmp(seed32, want_seed, 32) == 0);
        memcpy(bd.seed32, seed32, 32);
        bd.cached_ctr = 0;
        bd.has_blk = 0;
        for (k = 1; k < 6; k++) {
            p521_scalar a_got, a_want;
            unsigned char buf[66];
            int ov = 0;
            p521_schnorrsig_batch_randomizer(&a_got, &bd, k);
            memset(buf, 0, 50);
            memcpy(buf + 50, want_a[k - 1], 16);
            p521_scalar_set_b66(&a_want, buf, &ov);
            CHECK(!ov && p521_scalar_eq(&a_got, &a_want));
        }
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc5, sig_p, msg_p, msg_l, pk_p, 6) == 1);
        sigs[3][130] ^= 0x01U;
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc5, sig_p, msg_p, msg_l, pk_p, 6) == 0);
        secp521r1_scratch_space_destroy(ctx, sc5);
    }

    secp521r1_scratch_space_destroy(ctx, sc_tiny);
    secp521r1_scratch_space_destroy(ctx, sc_chunk);
    secp521r1_scratch_space_destroy(ctx, sc_full);
}

int main(void) {
    secp521r1_context *ctx;
    p521_ge pts[65];
    p521_gej ptsj[65];
    int i, j;

    printf("Running full-order P-521 exhaustive small-multiple tests...\n");
    ctx = secp521r1_context_create(SECP521R1_CONTEXT_NONE);
    CHECK(ctx != NULL);

    /* Build [0*G, 1*G, ..., 64*G] and verify ecmult_gen, ecmult_const, ecmult,
     * group add/double/Brier-Joye CT, and Half-GCD across all 65 points. */
    p521_ge_set_infinity(&pts[0]);
    p521_gej_set_infinity(&ptsj[0]);
    for (i = 1; i <= 64; i++) {
        p521_scalar s;
        p521_gej r_gen, r_const, r_var;
        p521_gej_add_ge_var(&ptsj[i], &ptsj[i - 1], &p521_ge_const_g, NULL);
        p521_ge_set_gej_var(&pts[i], &ptsj[i]);
        CHECK(p521_ge_is_valid_var(&pts[i]));

        p521_scalar_set_int(&s, (unsigned int)i);
        p521_ecmult_gen(&ctx->ecmult_gen_ctx, &r_gen, &s);
        p521_ecmult_const(&r_const, &p521_ge_const_g, &s);
        p521_ecmult(&r_var, NULL, NULL, &s);
        CHECK(p521_gej_eq_var(&r_gen, &ptsj[i]));
        CHECK(p521_gej_eq_var(&r_const, &ptsj[i]));
        CHECK(p521_gej_eq_var(&r_var, &ptsj[i]));

        /* Also test -i*G (high scalars near n) */
        p521_scalar_negate(&s, &s);
        p521_ecmult_gen(&ctx->ecmult_gen_ctx, &r_gen, &s);
        p521_ecmult_const(&r_const, &p521_ge_const_g, &s);
        p521_gej_neg(&r_var, &ptsj[i]);
        CHECK(p521_gej_eq_var(&r_gen, &r_var));
        CHECK(p521_gej_eq_var(&r_const, &r_var));
    }

    /* Verify scalar 0 / infinity across ecmult_gen, ecmult_const, ecmult, and antipa. */
    {
        p521_scalar zero;
        p521_gej r_gen, r_const, r_var, r_ant;
        p521_scalar_set_int(&zero, 0);
        p521_ecmult_gen(&ctx->ecmult_gen_ctx, &r_gen, &zero);
        p521_ecmult_const(&r_const, &p521_ge_const_g, &zero);
        p521_ecmult(&r_var, NULL, NULL, &zero);
        p521_ecmult_verify_antipa(&r_ant, &p521_ge_const_g, &zero, &p521_ge_const_g, &zero, 0, &zero);
        CHECK(p521_gej_is_infinity(&r_gen));
        CHECK(p521_gej_is_infinity(&r_const));
        CHECK(p521_gej_is_infinity(&r_var));
        CHECK(p521_gej_is_infinity(&r_ant));
    }

    /* Deterministic blinded ecmult_const edge-case test: q in {0, 1, 2, n-2, n-1}
     * tested against both extreme 128-bit multipliers b = 2^127 (even) and
     * b = 2^128 - 1 (odd), exercising both parities and q = 0 -> infinity. */
    {
        p521_scalar edge_q[5];
        p521_ecmult_const_blind blinds[2];
        int qi, bi;

        p521_scalar_set_int(&edge_q[0], 0);
        p521_scalar_set_int(&edge_q[1], 1);
        p521_scalar_set_int(&edge_q[2], 2);
        p521_scalar_negate(&edge_q[3], &edge_q[2]); /* n - 2 (odd) */
        p521_scalar_negate(&edge_q[4], &edge_q[1]); /* n - 1 (even) */

        p521_ecmult_const_blind_init(&blinds[0]);
        blinds[0].scalar_blind[3] = 0x80000000UL; /* exact 2^127 (even) */
        p521_fe_set_int(&blinds[0].z_blind, 7);
        blinds[0].enabled = 1;

        p521_ecmult_const_blind_init(&blinds[1]);
        blinds[1].scalar_blind[0] = 0xffffffffUL;
        blinds[1].scalar_blind[1] = 0xffffffffUL;
        blinds[1].scalar_blind[2] = 0xffffffffUL;
        blinds[1].scalar_blind[3] = 0xffffffffUL; /* exact 2^128 - 1 (odd) */
        p521_fe_set_int(&blinds[1].z_blind, 11);
        blinds[1].enabled = 1;

        for (qi = 0; qi < 5; qi++) {
            p521_gej ref_r;
            p521_ecmult_const(&ref_r, &p521_ge_const_g, &edge_q[qi]);
            for (bi = 0; bi < 2; bi++) {
                p521_gej got_r;
                p521_ecmult_const_blinded(&got_r, &p521_ge_const_g, &edge_q[qi], &blinds[bi]);
                CHECK(p521_gej_eq_var(&got_r, &ref_r));
            }
        }
    }

    /* Check all pairwise additions 0 <= i, j <= 64 with i + j <= 64 via CT Brier-Joye & madd-2007-bl. */
    for (i = 0; i <= 64; i++) {
        for (j = 0; j <= 64 - i; j++) {
            p521_gej s2;
            p521_gej_add_ge_var(&s2, &ptsj[i], &pts[j], NULL);
            CHECK(p521_gej_eq_var(&s2, &ptsj[i + j]));
            if (j > 0) {
                p521_gej s1;
                p521_gej_add_ge(&s1, &ptsj[i], &pts[j]);
                CHECK(p521_gej_eq_var(&s1, &ptsj[i + j]));
            }
        }
    }

    /* Randomized full-width 521-bit cross-check: ecmult_gen, ecmult_const, ecmult,
     * and p521_ecmult_verify_antipa against naive double-and-add reference! */
    {
        unsigned char seed[16] = { 0x52, 0x11, 0xaa, 0xbb, 0xcc, 0xdd, 0xee, 0xff,
                                   0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08 };
        int iter;
        p521_testrand_seed(seed);
        for (iter = 0; iter < 16; iter++) {
            unsigned char b1[66], b2[66], b3[66];
            p521_scalar k1, k2, k3, u, v, w;
            p521_gej ref1, ref2, ref3, got_gen, got_const, got_ecmult, got_ant, expected;
            p521_ge pA, pB;
            int ov;

            p521_testrand_b66_test(b1); b1[0] &= 0x01;
            p521_testrand_b66_test(b2); b2[0] &= 0x01;
            p521_testrand_b66_test(b3); b3[0] &= 0x01;
            p521_scalar_set_b66(&k1, b1, &ov);
            p521_scalar_set_b66(&k2, b2, &ov);
            p521_scalar_set_b66(&k3, b3, &ov);
            if (p521_scalar_is_zero(&k1)) p521_scalar_set_int(&k1, 1);
            if (p521_scalar_is_zero(&k2)) p521_scalar_set_int(&k2, 2);

            gej_mul_simple_ex(&ref1, &p521_ge_const_g, &k1);
            p521_ecmult_gen(&ctx->ecmult_gen_ctx, &got_gen, &k1);
            p521_ecmult_const(&got_const, &p521_ge_const_g, &k1);
            CHECK(p521_gej_eq_var(&got_gen, &ref1));
            CHECK(p521_gej_eq_var(&got_const, &ref1));

            pA = pts[(iter % 60) + 1];
            pB = pts[(iter % 53) + 5];
            gej_mul_simple_ex(&ref1, &pA, &k1);
            gej_mul_simple_ex(&ref2, &p521_ge_const_g, &k2);
            p521_gej_add_var(&expected, &ref1, &ref2, NULL);
            {
                p521_gej pAj;
                p521_gej_set_ge(&pAj, &pA);
                p521_ecmult(&got_ecmult, &pAj, &k1, &k2);
                CHECK(p521_gej_eq_var(&got_ecmult, &expected));
            }

            /* Antipa 3-point verify: u*pA +/- v*pB + w*G */
            {
                int u_neg = 0;
                CHECK(p521_scalar_half_gcd(&u, &u_neg, &v, &k1) == 1);
                w = k3;
                p521_ecmult_verify_antipa(&got_ant, &pA, &u, &pB, &v, u_neg, &w);
                gej_mul_simple_ex(&ref1, &pA, &u);
                gej_mul_simple_ex(&ref2, &pB, &v);
                if (u_neg) p521_gej_neg(&ref2, &ref2);
                gej_mul_simple_ex(&ref3, &p521_ge_const_g, &w);
                p521_gej_add_var(&expected, &ref1, &ref2, NULL);
                p521_gej_add_var(&expected, &expected, &ref3, NULL);
                CHECK(p521_gej_eq_var(&got_ant, &expected));
            }
        }
    }

    /* Test x = 0 valid curve points (0, +/-sqrt(b)) across doubling, addition, ecmult_const. */
    {
        unsigned char z66[66];
        p521_ge p0, p0_neg;
        p521_gej p0j, sum, dbl, c2;
        p521_scalar two;
        memset(z66, 0, sizeof(z66));
        CHECK(p521_eckey_pubkey_parse_packed(&p0, z66) == 0);
        z66[0] = 0x08U;
        CHECK(p521_eckey_pubkey_parse_packed(&p0, z66) == 1);
        CHECK(p521_fe_is_zero(&p0.x));
        CHECK(p521_ge_is_valid_var(&p0));
        p521_ge_neg(&p0_neg, &p0);
        p521_gej_set_ge(&p0j, &p0);
        p521_gej_add_ge(&sum, &p0j, &p0_neg);
        CHECK(p521_gej_is_infinity(&sum));
        p521_gej_add_ge(&dbl, &p0j, &p0);
        p521_scalar_set_int(&two, 2);
        p521_ecmult_const(&c2, &p0, &two);
        CHECK(p521_gej_eq_var(&dbl, &c2));
    }

    /* Differential test: p521_ecmult_short_a vs p521_ecmult across boundary
     * scalars na < 2^261, ng in {0, 1, 2^261-1, 2^261, 2^261+1, n-1}, a = +-G,
     * and exact cancellation to infinity. */
    {
        static const unsigned char na_hex[4][66] = {
            { 0 }, /* 0 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1 }, /* 1 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff }, /* 2^256 - 1 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0x1f,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff }  /* 2^261 - 1 */
        };
        static const unsigned char ng_hex[6][66] = {
            { 0 }, /* 0 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1 }, /* 1 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0x1f,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff }, /* 2^261 - 1 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0x20,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 }, /* 2^261 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0x20,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1 }, /* 2^261 + 1 */
            { 0x01,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xfa,0x51,0x86,0x87,0x83,0xbf,0x2f,0x96,0x6b,0x7f,0xcc,0x01,0x48,0xf7,0x09,
              0xa5,0xd0,0x3b,0xb5,0xc9,0xb8,0x89,0x9c,0x47,0xae,0xbb,0x6f,0xb7,0x1e,0x91,0x38,0x64,0x08 } /* n - 1 */
        };
        p521_ge g = p521_ge_const_g;
        p521_ge neg_g;
        p521_gej base_j, got_j, ref_j;
        p521_scalar na, ng;
        int ia, ig, sgn, ov;
        p521_ge_neg(&neg_g, &g);
        for (sgn = 0; sgn < 2; sgn++) {
            const p521_ge *pt = sgn ? &neg_g : &g;
            p521_gej_set_ge(&base_j, pt);
            for (ia = 0; ia < 4; ia++) {
                p521_scalar_set_b66(&na, na_hex[ia], &ov);
                CHECK(!ov);
                for (ig = 0; ig < 6; ig++) {
                    p521_scalar_set_b66(&ng, ng_hex[ig], &ov);
                    CHECK(!ov);
                    p521_ecmult_short_a(&got_j, pt, &na, &ng);
                    p521_ecmult(&ref_j, &base_j, &na, &ng);
                    CHECK(p521_gej_eq_var(&got_j, &ref_j));
                }
            }
        }
        /* Exact cancellation to infinity: (2^261 - 1)*(-G) + (2^261 - 1)*G == O. */
        p521_scalar_set_b66(&na, na_hex[3], &ov);
        CHECK(!ov);
        p521_ecmult_short_a(&got_j, &neg_g, &na, &na);
        CHECK(p521_gej_is_infinity(&got_j));

        /* Global-Z and variable-time tangent-doubling helpers: non-affine a->z != 1
         * in p521_ecmult, tangent_double_n_var (infinity, count=0..6, z_sq != NULL),
         * coz_odd_multiples_globalz (n=1,2,8), and E'(z) doubling/cancellation branches. */
        {
            p521_fe z_sc, z_sq;
            p521_ge pre[8], ref_pt, neg_pt, got_pt;
            p521_fe hc[8];
            p521_gej inf_j, scaled_j, t_got, t_ref;
            int cnt, sz;
            p521_fe_set_int(&z_sc, 13);
            p521_fe_sqr(&z_sq, &z_sc);

            /* Non-affine input a->z != 1 in p521_ecmult. */
            p521_gej_set_ge(&scaled_j, &g);
            p521_gej_rescale(&scaled_j, &z_sc);
            p521_scalar_set_int(&na, 7);
            p521_scalar_set_int(&ng, 19);
            p521_ecmult(&got_j, &scaled_j, &na, &ng);
            p521_scalar_set_int(&ng, 26);
            p521_ecmult(&ref_j, NULL, NULL, &ng);
            CHECK(p521_gej_eq_var(&got_j, &ref_j));

            /* tangent_double_n_var on infinity and count=0..6 (z_sq NULL and non-NULL). */
            p521_gej_set_infinity(&inf_j);
            p521_gej_tangent_double_n_var(&inf_j, 5, NULL);
            CHECK(p521_gej_is_infinity(&inf_j));
            p521_gej_tangent_double_n_var(&inf_j, 5, &z_sq);
            CHECK(p521_gej_is_infinity(&inf_j));

            for (cnt = 0; cnt <= 6; cnt++) {
                p521_gej_set_ge(&t_ref, &g);
                t_got = t_ref;
                p521_gej_tangent_double_n_var(&t_got, cnt, NULL);
                {
                    int step;
                    for (step = 0; step < cnt; step++) {
                        p521_gej_double_var(&t_ref, &t_ref, NULL);
                    }
                }
                CHECK(p521_gej_eq_var(&t_got, &t_ref));

                /* Isomorphic curve E'(z_sc): start at (gx*z^2, gy*z^3, 1). */
                p521_ge_set_ge_zinv(&ref_pt, &g, &z_sc);
                p521_gej_set_ge(&t_got, &ref_pt);
                p521_gej_tangent_double_n_var(&t_got, cnt, &z_sq);
                p521_fe_mul(&t_got.z, &t_got.z, &z_sc);
                CHECK(p521_gej_eq_var(&t_got, &t_ref));
            }

            /* E'(z_sc) add_ge_z_var & add_zinv_z_var doubling + cancellation branches. */
            p521_ge_set_ge_zinv(&ref_pt, &g, &z_sc);
            p521_ge_neg(&neg_pt, &ref_pt);
            p521_gej_set_ge(&t_got, &ref_pt);
            p521_gej_add_ge_z_var(&t_got, &t_got, &ref_pt, &z_sq);
            p521_fe_mul(&t_got.z, &t_got.z, &z_sc);
            p521_gej_set_ge(&t_ref, &g);
            p521_gej_double_var(&t_ref, &t_ref, NULL);
            CHECK(p521_gej_eq_var(&t_got, &t_ref));
            p521_gej_set_ge(&t_got, &ref_pt);
            p521_gej_add_ge_z_var(&t_got, &t_got, &neg_pt, &z_sq);
            CHECK(p521_gej_is_infinity(&t_got));

            p521_gej_set_ge(&t_got, &ref_pt);
            p521_gej_add_zinv_z_var(&t_got, &t_got, &g, &z_sc, &z_sq);
            p521_fe_mul(&t_got.z, &t_got.z, &z_sc);
            CHECK(p521_gej_eq_var(&t_got, &t_ref));
            p521_gej_set_ge(&t_got, &ref_pt);
            p521_gej_add_zinv_z_var(&t_got, &t_got, &neg_g, &z_sc, &z_sq);
            CHECK(p521_gej_is_infinity(&t_got));

            /* coz_odd_multiples_globalz for n=1, 2, 8. */
            for (sz = 1; sz <= 8; sz = (sz == 1 ? 2 : (sz == 2 ? 8 : 9))) {
                p521_fe gz, gz_inv;
                int j;
                CHECK(p521_coz_odd_multiples_globalz(sz, pre, hc, &gz, &g) == 1);
                p521_fe_inv_var(&gz_inv, &gz);
                for (j = 0; j < sz; j++) {
                    p521_scalar kj;
                    p521_ge_set_ge_zinv(&got_pt, &pre[j], &gz_inv);
                    p521_scalar_set_int(&kj, (unsigned int)(2 * j + 1));
                    p521_ecmult(&t_ref, NULL, NULL, &kj);
                    p521_ge_set_gej_var(&ref_pt, &t_ref);
                    CHECK(p521_ge_eq_var(&got_pt, &ref_pt));
                }
            }
        }
    }

    test_ecmult_multi_scratch(ctx);

    /* Direct tests of p521_ecmult_batch_comb asserting return == 1 and exact
     * match against gej_mul_simple_ex across all 3 tiers (0, 1, 2, 2^128-1,
     * 2^128, 2^384-1, 2^384, n-2, n-1), infinity points, group sizes 1..9,
     * and forced x-collisions asserting return == 0 + restored scratch. */
    {
        secp521r1_scratch_space *sc_comb = secp521r1_scratch_space_create(ctx, 256U * 1024U);
        p521_ge pts[11], neg_p0;
        p521_scalar scs[11], g_sc;
        p521_gej got, ref, term;
        size_t i, n, max_before;
        static const unsigned char sc_b66[9][66] = {
            { 0 }, /* 0 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1 }, /* 1 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2 }, /* 2 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff }, /* 2^128 - 1 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,
              0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 }, /* 2^128 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff }, /* 2^384 - 1 */
            { 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,
              0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
              0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 }, /* 2^384 */
            { 0x01,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xfa,0x51,0x86,0x87,0x83,0xbf,0x2f,0x96,0x6b,0x7f,0xcc,0x01,0x48,0xf7,0x09,
              0xa5,0xd0,0x3b,0xb5,0xc9,0xb8,0x89,0x9c,0x47,0xae,0xbb,0x6f,0xb7,0x1e,0x91,0x38,0x64,0x07 }, /* n - 2 */
            { 0x01,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
              0xff,0xfa,0x51,0x86,0x87,0x83,0xbf,0x2f,0x96,0x6b,0x7f,0xcc,0x01,0x48,0xf7,0x09,
              0xa5,0xd0,0x3b,0xb5,0xc9,0xb8,0x89,0x9c,0x47,0xae,0xbb,0x6f,0xb7,0x1e,0x91,0x38,0x64,0x08 } /* n - 1 */
        };
        CHECK(sc_comb != NULL);
        {
            unsigned char pseed[16] = { 0x42, 0x52, 0x10, 0x99, 0xaa, 0xbb, 0xcc, 0xdd,
                                        0x11, 0x22, 0x33, 0x44, 0x55, 0x66, 0x77, 0x88 };
            p521_testrand_seed(pseed);
        }
        for (i = 0; i < 11; i++) {
            unsigned char kb[66];
            p521_scalar k;
            p521_gej pj;
            int ov = 0;
            p521_testrand_b66_test(kb);
            kb[0] &= 0x01;
            p521_scalar_set_b66(&k, kb, &ov);
            if (ov || p521_scalar_is_zero(&k)) {
                p521_scalar_set_int(&k, (unsigned int)(101 + i * i * 17));
            }
            p521_ecmult_gen(&ctx->ecmult_gen_ctx, &pj, &k);
            p521_ge_set_gej_var(&pts[i], &pj);
        }
        for (i = 0; i < 9; i++) {
            int ov = 0;
            p521_scalar_set_b66(&scs[i], sc_b66[i], &ov);
            CHECK(!ov);
        }
        p521_scalar_set_int(&scs[9], 0x12345U);
        p521_scalar_set_int(&scs[10], 0x54321U);
        p521_ge_set_infinity(&pts[10]);
        p521_scalar_set_int(&g_sc, 987654321U);

        /* Boundary-scalar & group-size sweep (n = 1..11, both with and without g_sc). */
        for (n = 1; n <= 11; n++) {
            int wg;
            for (wg = 0; wg <= 1; wg++) {
                const p521_scalar *gp = wg ? &g_sc : NULL;
                p521_gej_set_infinity(&ref);
                if (gp != NULL) {
                    gej_mul_simple_ex(&ref, &p521_ge_const_g, gp);
                }
                for (i = 0; i < n; i++) {
                    if (!p521_scalar_is_zero(&scs[i]) && !pts[i].infinity) {
                        gej_mul_simple_ex(&term, &pts[i], &scs[i]);
                        p521_gej_add_var(&ref, &ref, &term, NULL);
                    }
                }
                CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_comb, &got, gp, pts, scs, n) == 1);
                CHECK(p521_gej_eq_var(&got, &ref));
            }
        }

        /* Single-tier group sizes 1..9 in the 128-bit, 384-bit, and 521-bit tiers
         * using varied scalars (exercising nonzero table indices, negated lookups, and even fixups). */
        {
            p521_scalar sc_short[9], sc_med[9], sc_full[9];
            for (i = 0; i < 9; i++) {
                unsigned char sb[66];
                int ov = 0;
                p521_scalar_set_b66(&sc_short[i], sc_b66[3], &ov); /* 2^128 - 1 */
                CHECK(!ov);
                p521_scalar_set_b66(&sc_med[i], sc_b66[5], &ov); /* 2^384 - 1 */
                CHECK(!ov);
                p521_scalar_set_b66(&sc_full[i], sc_b66[6], &ov); /* 2^384 */
                CHECK(!ov);
                if (i == 3) {
                    p521_scalar_set_b66(&sc_full[i], sc_b66[7], &ov); /* n - 2 */
                    CHECK(!ov);
                } else if (i > 0) {
                    memset(sb, 0, 66);
                    sb[65] = (unsigned char)(i * 19 + 3);
                    sb[64] = (unsigned char)(i * 37);
                    p521_scalar_negate(&sc_short[i], &sc_short[i]);
                    {
                        p521_scalar d_sc;
                        p521_scalar_set_b66(&d_sc, sb, &ov);
                        CHECK(!ov);
                        p521_scalar_add(&sc_short[i], &sc_short[i], &d_sc);
                        p521_scalar_negate(&sc_short[i], &sc_short[i]);
                        p521_scalar_negate(&sc_med[i], &sc_med[i]);
                        p521_scalar_add(&sc_med[i], &sc_med[i], &d_sc);
                        p521_scalar_negate(&sc_med[i], &sc_med[i]);
                        p521_scalar_add(&sc_full[i], &sc_full[i], &d_sc);
                    }
                }
            }
            for (n = 1; n <= 9; n++) {
                p521_gej_set_infinity(&ref);
                for (i = 0; i < n; i++) {
                    gej_mul_simple_ex(&term, &pts[i], &sc_short[i]);
                    p521_gej_add_var(&ref, &ref, &term, NULL);
                }
                CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_comb, &got, NULL, pts, sc_short, n) == 1);
                CHECK(p521_gej_eq_var(&got, &ref));

                p521_gej_set_infinity(&ref);
                for (i = 0; i < n; i++) {
                    gej_mul_simple_ex(&term, &pts[i], &sc_med[i]);
                    p521_gej_add_var(&ref, &ref, &term, NULL);
                }
                CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_comb, &got, NULL, pts, sc_med, n) == 1);
                CHECK(p521_gej_eq_var(&got, &ref));

                p521_gej_set_infinity(&ref);
                for (i = 0; i < n; i++) {
                    gej_mul_simple_ex(&term, &pts[i], &sc_full[i]);
                    p521_gej_add_var(&ref, &ref, &term, NULL);
                }
                CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_comb, &got, NULL, pts, sc_full, n) == 1);
                CHECK(p521_gej_eq_var(&got, &ref));
            }
        }

        /* Multi-group batching (n=20) with tight scratch (128/128), medium scratch
         * (512/384, sized via sizeof so 21x25+VERIFY hits it too), and 512 KB scratch
         * (1024/521 single-inversion band), plus p521_ecmult_multi_var comb path. */
        {
            p521_ge pts20[20];
            p521_scalar scs20[20];
            struct ex_multi_data mcb;
            size_t tight_sz = p521_batch_comb_min_scratch_bytes(20) + P521_BATCH_COMB_SCRATCH_OBJECTS * 16 + 1024;
            size_t med_sz = 521U * sizeof(p521_ge) + 512U * sizeof(p521_ge)
                          + 2U * 384U * sizeof(p521_fe) + (384U + 60U) * sizeof(size_t) + 521U
                          + P521_BATCH_COMB_SCRATCH_OBJECTS * 16 + 1024;
            secp521r1_scratch_space *sc_tight = secp521r1_scratch_space_create(ctx, tight_sz);
            secp521r1_scratch_space *sc_med512 = secp521r1_scratch_space_create(ctx, med_sz);
            secp521r1_scratch_space *sc_big512 = secp521r1_scratch_space_create(ctx, 512U * 1024U);
            size_t max_big_before;
            CHECK(sc_tight != NULL && sc_med512 != NULL && sc_big512 != NULL);
            for (i = 0; i < 20; i++) {
                unsigned char kb[66];
                p521_scalar k, d_sc;
                p521_gej pj;
                int ov = 0;
                p521_testrand_b66_test(kb);
                kb[0] &= 0x01;
                p521_scalar_set_b66(&k, kb, &ov);
                if (ov || p521_scalar_is_zero(&k)) {
                    p521_scalar_set_int(&k, (unsigned int)(701 + i * 29));
                }
                p521_ecmult_gen(&ctx->ecmult_gen_ctx, &pj, &k);
                p521_ge_set_gej_var(&pts20[i], &pj);
                /* Subtract a small offset on every index so scalars stay inside their tier
                 * and exercise nonzero table indices / negated lookups in every group. */
                p521_scalar_set_b66(&scs20[i], sc_b66[(i % 3 == 0) ? 3 : ((i % 3 == 1) ? 5 : 7)], &ov);
                CHECK(!ov);
                p521_scalar_set_int(&d_sc, (unsigned int)(i * 17 + 1));
                p521_scalar_negate(&d_sc, &d_sc);
                p521_scalar_add(&scs20[i], &scs20[i], &d_sc);
            }
            p521_gej_set_infinity(&ref);
            gej_mul_simple_ex(&ref, &p521_ge_const_g, &g_sc);
            for (i = 0; i < 20; i++) {
                gej_mul_simple_ex(&term, &pts20[i], &scs20[i]);
                p521_gej_add_var(&ref, &ref, &term, NULL);
            }
            CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_tight, &got, &g_sc, pts20, scs20, 20) == 1);
            CHECK(p521_gej_eq_var(&got, &ref));
            CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_med512, &got, &g_sc, pts20, scs20, 20) == 1);
            CHECK(p521_gej_eq_var(&got, &ref));
            CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_big512, &got, &g_sc, pts20, scs20, 20) == 1);
            CHECK(p521_gej_eq_var(&got, &ref));

            mcb.pts = pts20;
            mcb.scs = scs20;
            mcb.fail_idx = (size_t)-1;
            CHECK(p521_ecmult_multi_var(&ctx->error_callback, sc_comb, &got, &g_sc, ex_multi_cb, &mcb, 11) == 1);
            p521_gej_set_infinity(&ref);
            gej_mul_simple_ex(&ref, &p521_ge_const_g, &g_sc);
            for (i = 0; i < 11; i++) {
                gej_mul_simple_ex(&term, &pts20[i], &scs20[i]);
                p521_gej_add_var(&ref, &ref, &term, NULL);
            }
            CHECK(p521_gej_eq_var(&got, &ref));

            max_big_before = secp256k1_scratch_max_allocation(&ctx->error_callback, sc_comb, 0);
            mcb.fail_idx = 4;
            CHECK(p521_ecmult_multi_var(&ctx->error_callback, sc_comb, &got, &g_sc, ex_multi_cb, &mcb, 11) == 0);
            CHECK(secp256k1_scratch_max_allocation(&ctx->error_callback, sc_comb, 0) == max_big_before);

            /* Cross-group collision (singleton short-tier pt == singleton full-tier pt -> hits indexed add collision)
             * and later-group collision (group 1 of a 2-group short-tier build). */
            {
                p521_ge col_m[10];
                p521_scalar col_s[10];
                size_t ci;
                int ov = 0;
                for (ci = 0; ci < 10; ci++) {
                    col_m[ci] = pts20[ci];
                    p521_scalar_set_int(&col_s[ci], (unsigned int)(2 * ci + 1));
                }
                /* Later-group collision: pts[6] == pts[7] inside group 1 of short tier. */
                col_m[7] = pts20[6];
                CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_big512, &got, NULL, col_m, col_s, 10) == 0);
                /* Cross-tier accumulator collision: singleton pts[0] in short tier (scalar 1)
                 * and singleton pts[0] in full tier (scalar 2^384), with col_s[1..6] == 0 so
                 * the med tier stays empty and full tier hits dx == 0 in indexed batch add. */
                col_m[7] = pts20[0];
                for (ci = 1; ci < 7; ci++) {
                    p521_scalar_set_int(&col_s[ci], 0);
                }
                p521_scalar_set_b66(&col_s[7], sc_b66[6], &ov); /* 2^384 (full tier) */
                CHECK(!ov);
                CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_big512, &got, NULL, col_m, col_s, 8) == 0);
            }

            secp521r1_scratch_space_destroy(ctx, sc_tight);
            secp521r1_scratch_space_destroy(ctx, sc_med512);
            secp521r1_scratch_space_destroy(ctx, sc_big512);
        }

        /* Direct tests of p521_eckey_pubkey_parse_packed_2way (x=0, G, all 4 parity combos, x==p, bad headers, off-curve x). */
        {
            p521_fe zero;
            p521_ge p0, neg_p0_loc, g_cp = p521_ge_const_g, neg_g, q0, q1;
            unsigned char enc_p0[66], enc_g[66], enc_bad_hdr[66], enc_bad_x[66], enc_xp[66];
            int o0, o1;
            p521_fe_set_int(&zero, 0);
            CHECK(p521_ge_set_xo_var(&p0, &zero, 0) == 1);
            p521_ge_neg(&neg_p0_loc, &p0);
            p521_ge_neg(&neg_g, &g_cp);
            CHECK(p521_eckey_pubkey_serialize_packed(&p0, enc_p0) == 1);
            CHECK(p521_eckey_pubkey_serialize_packed(&g_cp, enc_g) == 1);
            for (o0 = 0; o0 <= 1; o0++) {
                for (o1 = 0; o1 <= 1; o1++) {
                    unsigned char e0[66], e1[66];
                    memcpy(e0, enc_p0, 66);
                    memcpy(e1, enc_g, 66);
                    e0[0] = (unsigned char)((e0[0] & 0xfdU) | (o0 ? 0x02U : 0x00U));
                    e1[0] = (unsigned char)((e1[0] & 0xfdU) | (o1 ? 0x02U : 0x00U));
                    CHECK(p521_eckey_pubkey_parse_packed_2way(&q0, &q1, e0, e1) == 1);
                    CHECK(p521_ge_eq_var(&q0, o0 ? &neg_p0_loc : &p0));
                    CHECK(p521_ge_eq_var(&q1, o1 ? &neg_g : &g_cp));
                }
            }
            memcpy(enc_bad_hdr, enc_g, 66);
            enc_bad_hdr[0] = 0x00;
            memset(enc_bad_x, 0, 66);
            enc_bad_x[0] = 0x08;
            enc_bad_x[65] = 0x03;
            memset(enc_xp, 0xff, 66);
            enc_xp[0] = 0x09; /* x == 2^521 - 1 == p (non-canonical) */
            CHECK(p521_eckey_pubkey_parse_packed_2way(&q0, &q1, enc_bad_hdr, enc_g) == 0);
            CHECK(p521_eckey_pubkey_parse_packed_2way(&q0, &q1, enc_p0, enc_bad_hdr) == 0);
            CHECK(p521_eckey_pubkey_parse_packed_2way(&q0, &q1, enc_bad_x, enc_g) == 0);
            CHECK(p521_eckey_pubkey_parse_packed_2way(&q0, &q1, enc_p0, enc_bad_x) == 0);
            CHECK(p521_eckey_pubkey_parse_packed_2way(&q0, &q1, enc_xp, enc_g) == 0);
            CHECK(p521_eckey_pubkey_parse_packed_2way(&q0, &q1, enc_p0, enc_xp) == 0);
        }

        /* Forced collisions (P_i == P_j and P_i == -P_j) must return 0 and restore scratch. */
        max_before = secp256k1_scratch_max_allocation(&ctx->error_callback, sc_comb, 0);
        {
            p521_ge col_pts[2];
            p521_scalar col_scs[2];
            col_pts[0] = pts[0];
            col_pts[1] = pts[0];
            p521_scalar_set_int(&col_scs[0], 3);
            p521_scalar_set_int(&col_scs[1], 5);
            CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_comb, &got, NULL, col_pts, col_scs, 2) == 0);
            CHECK(secp256k1_scratch_max_allocation(&ctx->error_callback, sc_comb, 0) == max_before);

            p521_ge_neg(&neg_p0, &pts[0]);
            col_pts[1] = neg_p0;
            CHECK(p521_ecmult_batch_comb(&ctx->error_callback, sc_comb, &got, NULL, col_pts, col_scs, 2) == 0);
            CHECK(secp256k1_scratch_max_allocation(&ctx->error_callback, sc_comb, 0) == max_before);
        }
        secp521r1_scratch_space_destroy(ctx, sc_comb);
    }

    secp521r1_context_destroy(ctx);
    printf("FULL-ORDER EXHAUSTIVE TESTS PASSED.\n");
    return 0;
}
#endif

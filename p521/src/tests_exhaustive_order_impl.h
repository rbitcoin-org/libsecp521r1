/***********************************************************************
 * Copyright (c) 2016 Andrew Poelstra                                  *
 * Copyright (c) 2026 libsecp521r1 contributors                        *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

/* True upstream-style EXHAUSTIVE_TEST_ORDER small-order exhaustive test suite
 * for NIST P-521 (a = -3 curves of prime orders 7, 17, 61 over F_(2^521 - 1)).
 * Included from p521/src/tests_exhaustive.c when compiled with
 * -DEXHAUSTIVE_TEST_ORDER=<7|17|61>. */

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
#include "ecmult_compute_table_impl.h"
#include "ecmult_gen_compute_table_impl.h"

static int failures = 0;

static void check_fail(const char *msg, int idx, int line) {
    fprintf(stderr, "FAIL: %s (idx %d) at %s:%d\n", msg, idx, __FILE__, line);
    failures++;
}

#define CHECK_EX(cond, msg, idx) do { \
    if (!(cond)) { \
        check_fail((msg), (idx), __LINE__); \
        if (failures >= 20) { \
            fprintf(stderr, "Aborting after 20 failures.\n"); \
            exit(EXIT_FAILURE); \
        } \
    } \
} while (0)

static void ex_scalar_bytes(unsigned char out[66], int v) {
    secp256k1_scalar sc;
    secp256k1_scalar_set_int(&sc, (unsigned int)v);
    secp256k1_scalar_get_b66(out, &sc);
}

static int ex_ecdsa_nonce_smallint(
    unsigned char *nonce,
    const unsigned char *msg,
    const unsigned char *key,
    const unsigned char *algo,
    void *data,
    unsigned int attempt
) {
    int *idata = (int *)data;
    (void)msg; (void)key; (void)algo;
    if (attempt >= (unsigned int)EXHAUSTIVE_TEST_ORDER) {
        return 0;
    }
    if (attempt > 0) {
        *idata = (*idata + 1) % EXHAUSTIVE_TEST_ORDER;
    }
    ex_scalar_bytes(nonce, *idata);
    return 1;
}

static void ex_test_scalar(void) {
    int a, b;
    for (a = 0; a < EXHAUSTIVE_TEST_ORDER; a++) {
        secp256k1_scalar sa, neg, half, inv, tmp;
        unsigned char buf[66];
        int over = -1;

        secp256k1_scalar_set_int(&sa, (unsigned int)a);
        secp256k1_scalar_get_b66(buf, &sa);
        secp256k1_scalar_set_b66(&tmp, buf, &over);
        CHECK_EX(over == 0 && secp256k1_scalar_eq(&tmp, &sa), "ex scalar bytes rt", a);
        CHECK_EX(secp256k1_scalar_is_zero(&sa) == (a == 0), "ex scalar is_zero", a);
        CHECK_EX(secp256k1_scalar_is_one(&sa) == (a == 1), "ex scalar is_one", a);
        CHECK_EX(secp256k1_scalar_is_high(&sa) == (a > EXHAUSTIVE_TEST_ORDER / 2), "ex scalar is_high", a);

        secp256k1_scalar_negate(&neg, &sa);
        secp256k1_scalar_add(&tmp, &sa, &neg);
        CHECK_EX(secp256k1_scalar_is_zero(&tmp), "ex scalar a + (-a) == 0", a);

        secp256k1_scalar_half(&half, &sa);
        secp256k1_scalar_add(&tmp, &half, &half);
        CHECK_EX(secp256k1_scalar_eq(&tmp, &sa), "ex scalar 2*half == a", a);

        secp256k1_scalar_inverse(&inv, &sa);
        if (a == 0) {
            CHECK_EX(secp256k1_scalar_is_zero(&inv), "ex scalar inv(0) == 0", a);
        } else {
            secp256k1_scalar_mul(&tmp, &sa, &inv);
            CHECK_EX(secp256k1_scalar_is_one(&tmp), "ex scalar a*inv == 1", a);
        }

        for (b = 0; b < EXHAUSTIVE_TEST_ORDER; b++) {
            secp256k1_scalar sb, sum, prod;
            int ov;
            secp256k1_scalar_set_int(&sb, (unsigned int)b);
            ov = secp256k1_scalar_add(&sum, &sa, &sb);
            CHECK_EX(ov == (a + b >= EXHAUSTIVE_TEST_ORDER), "ex scalar add ov", a * EXHAUSTIVE_TEST_ORDER + b);
            CHECK_EX((int)sum == (a + b) % EXHAUSTIVE_TEST_ORDER, "ex scalar add val", a * EXHAUSTIVE_TEST_ORDER + b);
            secp256k1_scalar_mul(&prod, &sa, &sb);
            CHECK_EX((int)prod == (a * b) % EXHAUSTIVE_TEST_ORDER, "ex scalar mul val", a * EXHAUSTIVE_TEST_ORDER + b);
        }
    }
}

static void ex_test_group(const secp256k1_ge *group, const secp256k1_gej *groupj) {
    int i, j;
    for (i = 0; i < EXHAUSTIVE_TEST_ORDER; i++) {
        secp256k1_gej d_ct, d_vt, neg_j;
        secp256k1_ge d_ge, neg_ge;

        secp256k1_gej_double(&d_ct, &groupj[i]);
        secp256k1_gej_double_var(&d_vt, &groupj[i], NULL);
        CHECK_EX(secp256k1_gej_eq_var(&d_ct, &groupj[(2 * i) % EXHAUSTIVE_TEST_ORDER]), "ex double CT", i);
        CHECK_EX(secp256k1_gej_eq_var(&d_vt, &groupj[(2 * i) % EXHAUSTIVE_TEST_ORDER]), "ex double VT", i);

        secp256k1_gej_neg(&neg_j, &groupj[i]);
        CHECK_EX(secp256k1_gej_eq_var(&neg_j, &groupj[(EXHAUSTIVE_TEST_ORDER - i) % EXHAUSTIVE_TEST_ORDER]), "ex gej_neg", i);
        secp256k1_ge_neg(&neg_ge, &group[i]);
        CHECK_EX(secp256k1_ge_eq_var(&neg_ge, &group[(EXHAUSTIVE_TEST_ORDER - i) % EXHAUSTIVE_TEST_ORDER]), "ex ge_neg", i);
        (void)d_ge;

        for (j = 0; j < EXHAUSTIVE_TEST_ORDER; j++) {
            int sum_idx = (i + j) % EXHAUSTIVE_TEST_ORDER;
            secp256k1_gej s_var, s_ge_var, s_ge_ct;
            secp256k1_gej_add_var(&s_var, &groupj[i], &groupj[j], NULL);
            CHECK_EX(secp256k1_gej_eq_var(&s_var, &groupj[sum_idx]), "ex gej_add_var", i * EXHAUSTIVE_TEST_ORDER + j);
            secp256k1_gej_add_ge_var(&s_ge_var, &groupj[i], &group[j], NULL);
            CHECK_EX(secp256k1_gej_eq_var(&s_ge_var, &groupj[sum_idx]), "ex gej_add_ge_var", i * EXHAUSTIVE_TEST_ORDER + j);
            if (j != 0) {
                /* Brier-Joye CT unified addition requires non-infinity affine b. */
                secp256k1_gej_add_ge(&s_ge_ct, &groupj[i], &group[j]);
                CHECK_EX(secp256k1_gej_eq_var(&s_ge_ct, &groupj[sum_idx]), "ex gej_add_ge CT", i * EXHAUSTIVE_TEST_ORDER + j);
            }
        }
    }
}

static void ex_test_ecmult(const secp521r1_context *ctx, const secp256k1_ge *group, const secp256k1_gej *groupj) {
    int a, b, p;
    for (a = 0; a < EXHAUSTIVE_TEST_ORDER; a++) {
        secp256k1_scalar sa;
        secp256k1_gej res;
        secp256k1_scalar_set_int(&sa, (unsigned int)a);

        /* ecmult_gen */
        secp256k1_ecmult_gen(&ctx->ecmult_gen_ctx, &res, &sa);
        CHECK_EX(secp256k1_gej_eq_var(&res, &groupj[a]), "ex ecmult_gen", a);

        /* ecmult_const over all points and all scalars */
        for (p = 1; p < EXHAUSTIVE_TEST_ORDER; p++) {
            int expected = (a * p) % EXHAUSTIVE_TEST_ORDER;
            secp256k1_ecmult_const(&res, &group[p], &sa);
            CHECK_EX(secp256k1_gej_eq_var(&res, &groupj[expected]), "ex ecmult_const", a * EXHAUSTIVE_TEST_ORDER + p);
        }

        /* ecmult(a * G + b * G) and p521_ecmult_verify_antipa */
        for (b = 0; b < EXHAUSTIVE_TEST_ORDER; b++) {
            secp256k1_scalar sb, sc;
            int expected = (a * 3 + b) % EXHAUSTIVE_TEST_ORDER;
            secp256k1_scalar_set_int(&sb, (unsigned int)b);
            secp256k1_ecmult(&res, &groupj[3 % EXHAUSTIVE_TEST_ORDER], &sa, &sb);
            CHECK_EX(secp256k1_gej_eq_var(&res, &groupj[expected]), "ex ecmult", a * EXHAUSTIVE_TEST_ORDER + b);

            /* Antipa verify multiply: a*group[2] - b*group[3] + 5*G */
            secp256k1_scalar_set_int(&sc, 5U);
            p521_ecmult_verify_antipa(&res, &group[2 % EXHAUSTIVE_TEST_ORDER], &sa,
                                      &group[3 % EXHAUSTIVE_TEST_ORDER], &sb, 1, &sc);
            expected = (a * (2 % EXHAUSTIVE_TEST_ORDER) + (EXHAUSTIVE_TEST_ORDER - (b * (3 % EXHAUSTIVE_TEST_ORDER)) % EXHAUSTIVE_TEST_ORDER) + 5) % EXHAUSTIVE_TEST_ORDER;
            CHECK_EX(secp256k1_gej_eq_var(&res, &groupj[expected]), "ex antipa", a * EXHAUSTIVE_TEST_ORDER + b);
        }
    }
}

static void ex_test_ecdsa_schnorr(const secp521r1_context *ctx) {
    int sk_i, k_i;
    for (sk_i = 1; sk_i < EXHAUSTIVE_TEST_ORDER; sk_i++) {
        unsigned char sk[66], msg64[64], sig132[132], aux32[32];
        secp521r1_pubkey pk;
        secp521r1_keypair kp;

        ex_scalar_bytes(sk, sk_i);
        CHECK_EX(secp521r1_ec_pubkey_create(ctx, &pk, sk) == 1, "ex pubkey_create", sk_i);
        CHECK_EX(secp521r1_keypair_create(ctx, &kp, sk) == 1, "ex keypair_create", sk_i);

        /* Schnorr sign + verify for every secret key */
        memset(msg64, (unsigned char)sk_i, sizeof(msg64));
        memset(aux32, (unsigned char)(sk_i ^ 0x5a), sizeof(aux32));
        if (secp521r1_schnorrsig_sign(ctx, sig132, msg64, 32, &kp, aux32)) {
            CHECK_EX(secp521r1_schnorrsig_verify(ctx, sig132, msg64, 32, &pk) == 1, "ex schnorr verify", sk_i);
        }

        /* ECDSA sign + verify across nonces */
        for (k_i = 1; k_i < EXHAUSTIVE_TEST_ORDER; k_i++) {
            secp521r1_ecdsa_signature sig;
            secp521r1_ecdsa_recoverable_signature rsig;
            int nonce_data = k_i;
            memset(msg64, 0, sizeof(msg64));
            msg64[63] = (unsigned char)((sk_i + k_i) % EXHAUSTIVE_TEST_ORDER);
            if (secp521r1_ecdsa_sign(ctx, &sig, msg64, sk, ex_ecdsa_nonce_smallint, &nonce_data)) {
                CHECK_EX(secp521r1_ecdsa_verify(ctx, &sig, msg64, &pk) == 1, "ex ecdsa verify", sk_i * EXHAUSTIVE_TEST_ORDER + k_i);
            }
            nonce_data = k_i;
            if (secp521r1_ecdsa_sign_recoverable(ctx, &rsig, msg64, sk, ex_ecdsa_nonce_smallint, &nonce_data)) {
                secp521r1_ecdsa_signature conv_sig;
                unsigned char ser1[132], ser2[132];
                int recid = -1;
                CHECK_EX(secp521r1_ecdsa_recoverable_signature_convert(ctx, &conv_sig, &rsig) == 1, "ex rsig convert", sk_i * EXHAUSTIVE_TEST_ORDER + k_i);
                CHECK_EX(secp521r1_ecdsa_verify(ctx, &conv_sig, msg64, &pk) == 1, "ex rsig verify", sk_i * EXHAUSTIVE_TEST_ORDER + k_i);
                CHECK_EX(secp521r1_ecdsa_recoverable_signature_serialize_compact(ctx, ser1, &recid, &rsig) == 1, "ex rsig ser", sk_i * EXHAUSTIVE_TEST_ORDER + k_i);
                CHECK_EX(recid >= 0 && recid <= 3, "ex recid range", sk_i * EXHAUSTIVE_TEST_ORDER + k_i);
                CHECK_EX(secp521r1_ecdsa_signature_serialize_compact(ctx, ser2, &conv_sig) == 1, "ex conv ser", sk_i * EXHAUSTIVE_TEST_ORDER + k_i);
                CHECK_EX(memcmp(ser1, ser2, 132) == 0, "ex rsig==sig", sk_i * EXHAUSTIVE_TEST_ORDER + k_i);
            }
        }
    }
}

int main(void) {
    secp521r1_context *ctx;
    secp256k1_ge group[EXHAUSTIVE_TEST_ORDER];
    secp256k1_gej groupj[EXHAUSTIVE_TEST_ORDER];
    unsigned char seed[32];
    int i;

    printf("Running true EXHAUSTIVE_TEST_ORDER=%d tests on genuine a=-3 P-521 field curve...\n", EXHAUSTIVE_TEST_ORDER);

    /* Populate runtime precomputed tables for the small-order generator. */
    secp256k1_ecmult_compute_two_tables(p521_pre_g, p521_pre_g_261, WINDOW_G, &secp256k1_ge_const_g);
    secp256k1_ecmult_gen_compute_table(&p521_ecmult_gen_prec_table[0][0], &secp256k1_ge_const_g, COMB_BLOCKS, COMB_TEETH, COMB_SPACING);

    ctx = secp521r1_context_create(SECP521R1_CONTEXT_NONE);
    CHECK_EX(ctx != NULL, "ctx create", 0);
    memset(seed, 0x42, sizeof(seed));
    CHECK_EX(secp521r1_context_randomize(ctx, seed) == 1, "ctx randomize", 0);

    /* Enumerate entire subgroup {0*G, 1*G, ..., (ORDER-1)*G}. */
    secp256k1_ge_set_infinity(&group[0]);
    secp256k1_gej_set_infinity(&groupj[0]);
    for (i = 1; i < EXHAUSTIVE_TEST_ORDER; i++) {
        secp256k1_gej_add_ge_var(&groupj[i], &groupj[i - 1], &secp256k1_ge_const_g, NULL);
        CHECK_EX(!secp256k1_gej_is_infinity(&groupj[i]), "subgroup non-inf", i);
        secp256k1_ge_set_gej_var(&group[i], &groupj[i]);
        CHECK_EX(secp256k1_ge_is_valid_var(&group[i]), "subgroup on curve", i);
    }
    {
        secp256k1_gej wrap;
        secp256k1_gej_add_ge_var(&wrap, &groupj[EXHAUSTIVE_TEST_ORDER - 1], &secp256k1_ge_const_g, NULL);
        CHECK_EX(secp256k1_gej_is_infinity(&wrap), "ORDER*G == O", EXHAUSTIVE_TEST_ORDER);
    }

    ex_test_scalar();
    ex_test_group(group, groupj);
    ex_test_ecmult(ctx, group, groupj);
    ex_test_ecdsa_schnorr(ctx);

    secp521r1_context_destroy(ctx);
    if (failures > 0) {
        fprintf(stderr, "EXHAUSTIVE_TEST_ORDER=%d FAILED (%d failures)\n", EXHAUSTIVE_TEST_ORDER, failures);
        return EXIT_FAILURE;
    }
    printf("EXHAUSTIVE_TEST_ORDER=%d ALL PASSED.\n", EXHAUSTIVE_TEST_ORDER);
    return EXIT_SUCCESS;
}

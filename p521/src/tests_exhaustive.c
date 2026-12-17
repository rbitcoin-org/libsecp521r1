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

int main(void) {
    secp521r1_context *ctx;
    secp256k1_ge pts[65];
    secp256k1_gej ptsj[65];
    int i, j;

    printf("Running full-order P-521 exhaustive small-multiple tests...\n");
    ctx = secp521r1_context_create(SECP521R1_CONTEXT_NONE);
    CHECK(ctx != NULL);

    /* Build [0*G, 1*G, ..., 64*G] and verify ecmult_gen, ecmult_const, ecmult,
     * group add/double/Brier-Joye CT, and Half-GCD across all 65 points. */
    secp256k1_ge_set_infinity(&pts[0]);
    secp256k1_gej_set_infinity(&ptsj[0]);
    for (i = 1; i <= 64; i++) {
        secp256k1_scalar s;
        secp256k1_gej r_gen, r_const, r_var;
        secp256k1_gej_add_ge_var(&ptsj[i], &ptsj[i - 1], &secp256k1_ge_const_g, NULL);
        secp256k1_ge_set_gej_var(&pts[i], &ptsj[i]);
        CHECK(secp256k1_ge_is_valid_var(&pts[i]));

        secp256k1_scalar_set_int(&s, (unsigned int)i);
        secp256k1_ecmult_gen(&ctx->ecmult_gen_ctx, &r_gen, &s);
        secp256k1_ecmult_const(&r_const, &secp256k1_ge_const_g, &s);
        secp256k1_ecmult(&r_var, NULL, NULL, &s);
        CHECK(secp256k1_gej_eq_var(&r_gen, &ptsj[i]));
        CHECK(secp256k1_gej_eq_var(&r_const, &ptsj[i]));
        CHECK(secp256k1_gej_eq_var(&r_var, &ptsj[i]));

        /* Also test -i*G (high scalars near n) */
        secp256k1_scalar_negate(&s, &s);
        secp256k1_ecmult_gen(&ctx->ecmult_gen_ctx, &r_gen, &s);
        secp256k1_ecmult_const(&r_const, &secp256k1_ge_const_g, &s);
        secp256k1_gej_neg(&r_var, &ptsj[i]);
        CHECK(secp256k1_gej_eq_var(&r_gen, &r_var));
        CHECK(secp256k1_gej_eq_var(&r_const, &r_var));
    }

    /* Check all pairwise additions i + j <= 64 via CT Brier-Joye & madd-2007-bl. */
    for (i = 0; i <= 32; i++) {
        for (j = 1; j <= 32; j++) {
            secp256k1_gej s1, s2;
            secp256k1_gej_add_ge(&s1, &ptsj[i], &pts[j]);
            secp256k1_gej_add_ge_var(&s2, &ptsj[i], &pts[j], NULL);
            CHECK(secp256k1_gej_eq_var(&s1, &ptsj[i + j]));
            CHECK(secp256k1_gej_eq_var(&s2, &ptsj[i + j]));
        }
    }

    /* Test x = 0 valid curve points (0, +/-sqrt(b)) across doubling, addition, ecmult_const. */
    {
        unsigned char z66[66];
        secp256k1_ge p0, p0_neg;
        secp256k1_gej p0j, sum, dbl, c2;
        secp256k1_scalar two;
        memset(z66, 0, sizeof(z66));
        CHECK(p521_eckey_pubkey_parse_packed(&p0, z66) == 1);
        CHECK(secp256k1_fe_is_zero(&p0.x));
        CHECK(secp256k1_ge_is_valid_var(&p0));
        secp256k1_ge_neg(&p0_neg, &p0);
        secp256k1_gej_set_ge(&p0j, &p0);
        secp256k1_gej_add_ge(&sum, &p0j, &p0_neg);
        CHECK(secp256k1_gej_is_infinity(&sum));
        secp256k1_gej_add_ge(&dbl, &p0j, &p0);
        secp256k1_scalar_set_int(&two, 2);
        secp256k1_ecmult_const(&c2, &p0, &two);
        CHECK(secp256k1_gej_eq_var(&dbl, &c2));
    }

    secp521r1_context_destroy(ctx);
    printf("FULL-ORDER EXHAUSTIVE TESTS PASSED.\n");
    return 0;
}
#endif

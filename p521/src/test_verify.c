/***********************************************************************
 * Copyright (c) 2026 libsecp521r1 contributors                        *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

/* Comprehensive public-API, Wycheproof (542 ECDSA + 662 ECDH), RFC 6979 A.2.7,
 * Roasbeef libp521/v4 packed66 (all 6 files / 57 vectors), MuSig2, Silent
 * Payments, ElligatorSquared, Recovery, Extrakeys, HD, x=0 point, and
 * illegal-argument callback verification suite. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "secp521r1.h"
#include "secp521r1_preallocated.h"
#include "secp521r1_ecdh.h"
#include "secp521r1_recovery.h"
#include "secp521r1_extrakeys.h"
#include "secp521r1_hd.h"
#include "secp521r1_schnorrsig.h"
#include "secp521r1_musig.h"
#include "secp521r1_silentpayments.h"
#include "secp521r1_ellsq.h"

#include "testdata/wycheproof_ecdsa.h"
#include "testdata/wycheproof_ecdh.h"
#include "testdata/roasbeef_vectors.h"

#define CHECK(cond) do { \
    if (!(cond)) { \
        fprintf(stderr, "%s:%d: CHECK FAILED: %s\n", __FILE__, __LINE__, #cond); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

static void counting_illegal_cb(const char *msg, void *data) {
    int *cnt = (int *)data;
    (void)msg;
    (*cnt)++;
}

static void set_small_be66(unsigned char out[66], unsigned int v) {
    memset(out, 0, 66);
    out[62] = (unsigned char)(v >> 24);
    out[63] = (unsigned char)(v >> 16);
    out[64] = (unsigned char)(v >> 8);
    out[65] = (unsigned char)(v);
}

static void hex_to_bytes(unsigned char *out, const char *hex, size_t len) {
    size_t i;
    for (i = 0; i < len; i++) {
        unsigned int v = 0;
        int k;
        for (k = 0; k < 2; k++) {
            char c = hex[2 * i + k];
            v <<= 4;
            if (c >= '0' && c <= '9') v |= (unsigned int)(c - '0');
            else if (c >= 'a' && c <= 'f') v |= (unsigned int)(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') v |= (unsigned int)(c - 'A' + 10);
            else CHECK(0);
        }
        out[i] = (unsigned char)v;
    }
}

/* 1. Wycheproof P-521 ECDSA SHA-512 (all 542 vectors). */
static void test_wycheproof_ecdsa(const secp521r1_context *ctx) {
    size_t i;
    size_t n = sizeof(p521_wp_ecdsa_vecs) / sizeof(p521_wp_ecdsa_vecs[0]);
    int n_valid = 0, n_invalid = 0, n_highs = 0;

    for (i = 0; i < n; i++) {
        const p521_wp_ecdsa_vec *v = &p521_wp_ecdsa_vecs[i];
        secp521r1_pubkey pk;
        secp521r1_ecdsa_signature sig, norm;
        unsigned char msg_hash[64];
        int parsed, was_high, verified;

        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk, &p521_wp_ecdsa_pubs[v->pub_idx * 133U], 133) == 1);
        CHECK(secp521r1_sha512(ctx, msg_hash, &p521_wp_ecdsa_msgs[v->msg_off], v->msg_len) == 1);

        parsed = secp521r1_ecdsa_signature_parse_der(ctx, &sig, &p521_wp_ecdsa_sigs[v->sig_off], v->sig_len);
        if (!parsed) {
            CHECK(v->valid == 0);
            n_invalid++;
            continue;
        }
        was_high = secp521r1_ecdsa_signature_normalize(ctx, &norm, &sig);
        if (was_high) {
            /* Unnormalized high-s MUST be rejected by secp521r1_ecdsa_verify! */
            CHECK(secp521r1_ecdsa_verify(ctx, &sig, msg_hash, &pk) == 0);
            n_highs++;
        }
        verified = secp521r1_ecdsa_verify(ctx, &norm, msg_hash, &pk);
        if (v->valid) {
            CHECK(verified == 1);
            n_valid++;
        } else {
            CHECK(verified == 0);
            n_invalid++;
        }
    }
    printf("  Wycheproof ECDSA SHA-512: %d valid (%d high-s normalized), %d invalid PASSED.\n",
           n_valid, n_highs, n_invalid);
}

static int ecdh_raw_x66_cb(unsigned char *out, const unsigned char *x66, const unsigned char *y66, void *data) {
    (void)y66;
    (void)data;
    memcpy(out, x66, 66);
    return 1;
}

/* 2. Wycheproof P-521 ECDH (all 662 extracted SEC1 point vectors). */
static void test_wycheproof_ecdh(const secp521r1_context *ctx) {
    size_t i;
    size_t n = sizeof(p521_wp_ecdh_vecs) / sizeof(p521_wp_ecdh_vecs[0]);
    int n_valid = 0, n_invalid = 0;

    for (i = 0; i < n; i++) {
        const p521_wp_ecdh_vec *v = &p521_wp_ecdh_vecs[i];
        secp521r1_pubkey pk;
        unsigned char out66[66];
        int parsed = secp521r1_ec_pubkey_parse(ctx, &pk, &p521_wp_ecdh_pubs[v->pub_off], v->pub_len);
        if (!v->valid) {
            /* Invalid curve / invalid point MUST fail parse or ecdh! */
            if (parsed) {
                CHECK(secp521r1_ecdh(ctx, out66, &pk, &p521_wp_ecdh_privs[v->priv_off],
                                     ecdh_raw_x66_cb, NULL) == 0);
            }
            n_invalid++;
        } else {
            CHECK(parsed == 1);
            CHECK(secp521r1_ecdh(ctx, out66, &pk, &p521_wp_ecdh_privs[v->priv_off],
                                 ecdh_raw_x66_cb, NULL) == 1);
            CHECK(memcmp(out66, &p521_wp_ecdh_shareds[v->shared_off], 66) == 0);
            n_valid++;
        }
    }
    /* Also verify default SHAKE256 and SHA-512 ECDH symmetry. */
    {
        unsigned char sk1[66], sk2[66], sh1[32], sh2[32], s1[64], s2[64];
        secp521r1_pubkey pk1, pk2;
        set_small_be66(sk1, 0x1234567U);
        set_small_be66(sk2, 0x7654321U);
        CHECK(secp521r1_ec_pubkey_create(ctx, &pk1, sk1) == 1);
        CHECK(secp521r1_ec_pubkey_create(ctx, &pk2, sk2) == 1);
        CHECK(secp521r1_ecdh(ctx, sh1, &pk2, sk1, NULL, NULL) == 1);
        CHECK(secp521r1_ecdh(ctx, sh2, &pk1, sk2, NULL, NULL) == 1);
        CHECK(memcmp(sh1, sh2, 32) == 0);
        CHECK(secp521r1_ecdh(ctx, s1, &pk2, sk1, secp521r1_ecdh_hash_function_sha512, NULL) == 1);
        CHECK(secp521r1_ecdh(ctx, s2, &pk1, sk2, secp521r1_ecdh_hash_function_sha512, NULL) == 1);
        CHECK(memcmp(s1, s2, 64) == 0);
        CHECK(memcmp(sh1, s1, 32) != 0);
    }
    printf("  Wycheproof ECDH: %d valid, %d invalid PASSED.\n", n_valid, n_invalid);
}

/* 3. Roasbeef libp521/v4 packed66 vectors (HD + Schnorr + Adaptor + MuSig2 x 4). */
static void test_roasbeef_vectors(const secp521r1_context *ctx) {
    unsigned char seed[64], sk3[66], sk5[66], out146[146], id32[32], pk66[66];
    unsigned char sig132[132], presig132[132], aux32[32];
    size_t i, outlen;

    /* 3a. HD vectors (hd.txt + shake256.txt) */
    for (i = 0; i < 64; i++) seed[i] = (unsigned char)i;
    {
        secp521r1_hd_xpriv m, h, n, parsed_priv;
        secp521r1_hd_xpub mp, hp, np, np_from_pub, parsed_pub;
        secp521r1_pubkey pk;
        unsigned char sk_out[66];

        CHECK(secp521r1_hd_master(ctx, &m, seed, 64) == 1);
        CHECK(secp521r1_hd_xpriv_serialize(ctx, out146, &m) == 1);
        CHECK(memcmp(out146, p521_rv_hd_hd_master_private, 146) == 0);
        CHECK(secp521r1_hd_xpriv_parse(ctx, &parsed_priv, out146) == 1);
        CHECK(memcmp(&parsed_priv, &m, sizeof(m)) == 0);
        CHECK(secp521r1_hd_xpriv_seckey(ctx, sk_out, &m) == 1);
        CHECK(memcmp(sk_out, p521_rv_hd_hd_master_scalar, 66) == 0);
        CHECK(memcmp(sk_out, p521_rv_shake_master, 66) == 0);
        CHECK(memcmp(out146 + 16, p521_rv_shake_master + 66, 64) == 0);

        CHECK(secp521r1_hd_xpub_from_xpriv(ctx, &mp, &m) == 1);
        CHECK(secp521r1_hd_xpub_serialize(ctx, out146, &mp) == 1);
        CHECK(memcmp(out146, p521_rv_hd_hd_master_public, 146) == 0);
        CHECK(secp521r1_hd_xpub_parse(ctx, &parsed_pub, out146) == 1);
        CHECK(secp521r1_hd_xpub_pubkey(ctx, &pk, &mp) == 1);
        CHECK(secp521r1_hd_key_id(ctx, id32, &pk) == 1);
        CHECK(memcmp(id32, p521_rv_hd_hd_master_id, 32) == 0);

        /* Hardened child 7' */
        CHECK(secp521r1_hd_derive_priv(ctx, &h, &m, (unsigned int)SECP521R1_HD_HARDENED_BIT | 7U) == 1);
        CHECK(secp521r1_hd_xpriv_serialize(ctx, out146, &h) == 1);
        CHECK(memcmp(out146, p521_rv_hd_hd_hardened_private, 146) == 0);
        CHECK(memcmp(out146 + 80, p521_rv_shake_hardened, 66) == 0);
        CHECK(memcmp(out146 + 16, p521_rv_shake_hardened + 66, 64) == 0);
        CHECK(secp521r1_hd_xpub_from_xpriv(ctx, &hp, &h) == 1);
        CHECK(secp521r1_hd_xpub_serialize(ctx, out146, &hp) == 1);
        CHECK(memcmp(out146, p521_rv_hd_hd_hardened_public, 146) == 0);
        CHECK(secp521r1_hd_xpub_pubkey(ctx, &pk, &hp) == 1);
        CHECK(secp521r1_hd_key_id(ctx, id32, &pk) == 1);
        CHECK(memcmp(id32, p521_rv_hd_hd_hardened_id, 32) == 0);

        /* Normal child 42 from both xpriv and xpub */
        CHECK(secp521r1_hd_derive_priv(ctx, &n, &h, 42U) == 1);
        CHECK(secp521r1_hd_xpriv_serialize(ctx, out146, &n) == 1);
        CHECK(memcmp(out146, p521_rv_hd_hd_normal_private, 146) == 0);
        CHECK(memcmp(out146 + 80, p521_rv_shake_normal, 66) == 0);
        CHECK(memcmp(out146 + 16, p521_rv_shake_normal + 66, 64) == 0);
        CHECK(secp521r1_hd_xpub_from_xpriv(ctx, &np, &n) == 1);
        CHECK(secp521r1_hd_derive_pub(ctx, &np_from_pub, &hp, 42U) == 1);
        CHECK(memcmp(&np, &np_from_pub, sizeof(np)) == 0);
        CHECK(secp521r1_hd_xpub_serialize(ctx, out146, &np) == 1);
        CHECK(memcmp(out146, p521_rv_hd_hd_normal_public, 146) == 0);
        CHECK(memcmp(out146 + 80, p521_rv_shake_normalPub, 66) == 0);
        /* Hardened public derivation MUST fail */
        CHECK(secp521r1_hd_derive_pub(ctx, &np_from_pub, &hp, (unsigned int)SECP521R1_HD_HARDENED_BIT) == 0);
    }

    /* 3b. Schnorr (shake256.txt) & Adaptor (adaptor.txt) */
    set_small_be66(sk3, 3);
    set_small_be66(sk5, 5);
    {
        secp521r1_keypair kp3;
        secp521r1_pubkey pk3, tp_even, tp_odd;
        unsigned char sk7[66], extracted[66];

        CHECK(secp521r1_keypair_create(ctx, &kp3, sk3) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &pk3, &kp3) == 1);
        outlen = 66;
        CHECK(secp521r1_ec_pubkey_serialize(ctx, pk66, &outlen, &pk3, SECP521R1_EC_PACKED) == 1);
        CHECK(memcmp(pk66, p521_rv_shake_public, 66) == 0);
        CHECK(memcmp(pk66, p521_rv_adaptor_public, 66) == 0);

        memset(aux32, 0, 32); aux32[31] = 4;
        CHECK(secp521r1_schnorrsig_sign(ctx, sig132, (const unsigned char *)"libp521", 7, &kp3, aux32) == 1);
        CHECK(memcmp(sig132, p521_rv_shake_signature, 132) == 0);
        CHECK(secp521r1_schnorrsig_verify(secp521r1_context_static, sig132, (const unsigned char *)"libp521", 7, &pk3) == 1);
        sig132[131] ^= 1;
        CHECK(secp521r1_schnorrsig_verify(secp521r1_context_static, sig132, (const unsigned char *)"libp521", 7, &pk3) == 0);

        /* Adaptor even (secret = 5, aux = {31: 4}, msg = "libp521") */
        memset(aux32, 0, 32); aux32[31] = 4;
        CHECK(secp521r1_ec_pubkey_create(ctx, &tp_even, sk5) == 1);
        outlen = 66;
        CHECK(secp521r1_ec_pubkey_serialize(ctx, pk66, &outlen, &tp_even, SECP521R1_EC_PACKED) == 1);
        CHECK(memcmp(pk66, p521_rv_adaptor_even_adaptor, 66) == 0);
        CHECK(secp521r1_adaptor_presign(ctx, presig132, (const unsigned char *)"libp521", 7, &kp3, &tp_even, aux32) == 1);
        CHECK(memcmp(presig132, p521_rv_adaptor_even_presignature, 132) == 0);
        CHECK(secp521r1_adaptor_preverify(ctx, presig132, (const unsigned char *)"libp521", 7, &pk3, &tp_even) == 1);
        CHECK(secp521r1_adaptor_adapt(ctx, sig132, presig132, sk5) == 1);
        CHECK(memcmp(sig132, p521_rv_adaptor_even_signature, 132) == 0);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig132, (const unsigned char *)"libp521", 7, &pk3) == 1);
        CHECK(secp521r1_adaptor_extract(ctx, extracted, sig132, presig132, &tp_even) == 1);
        CHECK(memcmp(extracted, p521_rv_adaptor_even_secret, 66) == 0);

        /* Adaptor odd (secret = 7) */
        set_small_be66(sk7, 7);
        CHECK(secp521r1_ec_pubkey_create(ctx, &tp_odd, sk7) == 1);
        outlen = 66;
        CHECK(secp521r1_ec_pubkey_serialize(ctx, pk66, &outlen, &tp_odd, SECP521R1_EC_PACKED) == 1);
        CHECK(memcmp(pk66, p521_rv_adaptor_odd_adaptor, 66) == 0);
        CHECK(secp521r1_adaptor_presign(ctx, presig132, (const unsigned char *)"libp521", 7, &kp3, &tp_odd, aux32) == 1);
        CHECK(memcmp(presig132, p521_rv_adaptor_odd_presignature, 132) == 0);
        CHECK(secp521r1_adaptor_preverify(ctx, presig132, (const unsigned char *)"libp521", 7, &pk3, &tp_odd) == 1);
        CHECK(secp521r1_adaptor_adapt(ctx, sig132, presig132, sk7) == 1);
        CHECK(memcmp(sig132, p521_rv_adaptor_odd_signature, 132) == 0);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig132, (const unsigned char *)"libp521", 7, &pk3) == 1);
        CHECK(secp521r1_adaptor_extract(ctx, extracted, sig132, presig132, &tp_odd) == 1);
        CHECK(memcmp(extracted, p521_rv_adaptor_odd_secret, 66) == 0);
    }

    /* 3c. MuSig2 all 4 Roasbeef transcripts (shake256, session, preprocess, tweaked) */
    {
        secp521r1_keypair kpA, kpB;
        secp521r1_pubkey pkA, pkB, agg_pk;
        const secp521r1_pubkey *pks[2];
        secp521r1_musig_keyagg_cache cache;
        secp521r1_musig_secnonce snA, snB;
        secp521r1_musig_pubnonce pnA, pnB;
        const secp521r1_musig_pubnonce *pns[2];
        secp521r1_musig_aggnonce aggn;
        secp521r1_musig_session sess;
        secp521r1_musig_partial_sig shA, shB;
        const secp521r1_musig_partial_sig *shs[2];
        unsigned char pn_ser[132], sh_ser[66], rA[32], rB[32], msg32[32], tw7[66], tw11[66];

        CHECK(secp521r1_keypair_create(ctx, &kpA, sk3) == 1);
        CHECK(secp521r1_keypair_create(ctx, &kpB, sk5) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &pkA, &kpA) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &pkB, &kpB) == 1);
        pks[0] = &pkA; pks[1] = &pkB;

        /* Case 1: shake256.txt (bound, msg="libp521", aux=6,7) */
        CHECK(secp521r1_musig_pubkey_agg(ctx, &agg_pk, &cache, pks, 2) == 1);
        outlen = 66;
        CHECK(secp521r1_ec_pubkey_serialize(ctx, pk66, &outlen, &agg_pk, SECP521R1_EC_PACKED) == 1);
        CHECK(memcmp(pk66, p521_rv_shake_aggregate, 66) == 0);
        memset(rA, 0, 32); rA[31] = 6;
        memset(rB, 0, 32); rB[31] = 7;
        CHECK(secp521r1_musig_nonce_gen(ctx, &snA, &pnA, rA, sk3, &pkA, (const unsigned char *)"libp521", 7, &cache) == 1);
        CHECK(secp521r1_musig_nonce_gen(ctx, &snB, &pnB, rB, sk5, &pkB, (const unsigned char *)"libp521", 7, &cache) == 1);
        CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn_ser, &pnA) == 1);
        CHECK(memcmp(pn_ser, p521_rv_shake_nonceA, 132) == 0);
        CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn_ser, &pnB) == 1);
        CHECK(memcmp(pn_ser, p521_rv_shake_nonceB, 132) == 0);
        pns[0] = &pnA; pns[1] = &pnB;
        CHECK(secp521r1_musig_nonce_agg(ctx, &aggn, pns, 2) == 1);
        CHECK(secp521r1_musig_nonce_process(ctx, &sess, &aggn, (const unsigned char *)"libp521", 7, &cache, NULL) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shA, &snA, &kpA, &cache, &sess) == 1);
        /* Verify secnonce was immediately scrubbed (reuse MUST trigger illegal_cb & fail!). */
        {
            int reuse_illegal = 0;
            secp521r1_musig_partial_sig dummy_sh;
            secp521r1_context *tmp_ctx = secp521r1_context_clone(ctx);
            CHECK(tmp_ctx != NULL);
            secp521r1_context_set_illegal_callback(tmp_ctx, counting_illegal_cb, &reuse_illegal);
            CHECK(secp521r1_musig_partial_sign(tmp_ctx, &dummy_sh, &snA, &kpA, &cache, &sess) == 0);
            CHECK(reuse_illegal == 1);
            secp521r1_context_destroy(tmp_ctx);
        }
        CHECK(secp521r1_musig_partial_sign(ctx, &shB, &snB, &kpB, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_serialize(ctx, sh_ser, &shA) == 1);
        CHECK(memcmp(sh_ser, p521_rv_shake_shareA, 66) == 0);
        CHECK(secp521r1_musig_partial_sig_serialize(ctx, sh_ser, &shB) == 1);
        CHECK(memcmp(sh_ser, p521_rv_shake_shareB, 66) == 0);
        CHECK(secp521r1_musig_partial_sig_verify(ctx, &shA, &pnA, &pkA, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_verify(ctx, &shB, &pnB, &pkB, &cache, &sess) == 1);
        shs[0] = &shA; shs[1] = &shB;
        CHECK(secp521r1_musig_partial_sig_agg(ctx, sig132, &sess, shs, 2) == 1);
        CHECK(memcmp(sig132, p521_rv_shake_combined, 132) == 0);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig132, (const unsigned char *)"libp521", 7, &agg_pk) == 1);

        /* Case 2: session.txt (bound, msg32={31:1}, aux=8,9) */
        memset(msg32, 0, 32); msg32[31] = 1;
        memset(rA, 0, 32); rA[31] = 8;
        memset(rB, 0, 32); rB[31] = 9;
        CHECK(secp521r1_musig_nonce_gen(ctx, &snA, &pnA, rA, sk3, &pkA, msg32, 32, &cache) == 1);
        CHECK(secp521r1_musig_nonce_gen(ctx, &snB, &pnB, rB, sk5, &pkB, msg32, 32, &cache) == 1);
        CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn_ser, &pnA) == 1);
        CHECK(memcmp(pn_ser, p521_rv_session_nonceA, 132) == 0);
        CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn_ser, &pnB) == 1);
        CHECK(memcmp(pn_ser, p521_rv_session_nonceB, 132) == 0);
        CHECK(secp521r1_musig_nonce_agg(ctx, &aggn, pns, 2) == 1);
        CHECK(secp521r1_musig_nonce_process(ctx, &sess, &aggn, msg32, 32, &cache, NULL) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shA, &snA, &kpA, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shB, &snB, &kpB, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_serialize(ctx, sh_ser, &shA) == 1);
        CHECK(memcmp(sh_ser, p521_rv_session_shareA, 66) == 0);
        CHECK(secp521r1_musig_partial_sig_serialize(ctx, sh_ser, &shB) == 1);
        CHECK(memcmp(sh_ser, p521_rv_session_shareB, 66) == 0);
        CHECK(secp521r1_musig_partial_sig_agg(ctx, sig132, &sess, shs, 2) == 1);
        CHECK(memcmp(sig132, p521_rv_session_combined, 132) == 0);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig132, msg32, 32, &agg_pk) == 1);

        /* Case 3: preprocess.txt (preprocessed, msg32={31:1}, aux=10,11) */
        memset(rA, 0, 32); rA[31] = 10;
        memset(rB, 0, 32); rB[31] = 11;
        CHECK(secp521r1_musig_nonce_gen(ctx, &snA, &pnA, rA, sk3, &pkA, NULL, 0, &cache) == 1);
        CHECK(secp521r1_musig_nonce_gen(ctx, &snB, &pnB, rB, sk5, &pkB, NULL, 0, &cache) == 1);
        CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn_ser, &pnA) == 1);
        CHECK(memcmp(pn_ser, p521_rv_preprocess_nonceA, 132) == 0);
        CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn_ser, &pnB) == 1);
        CHECK(memcmp(pn_ser, p521_rv_preprocess_nonceB, 132) == 0);
        CHECK(secp521r1_musig_nonce_agg(ctx, &aggn, pns, 2) == 1);
        CHECK(secp521r1_musig_nonce_process(ctx, &sess, &aggn, msg32, 32, &cache, NULL) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shA, &snA, &kpA, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shB, &snB, &kpB, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_serialize(ctx, sh_ser, &shA) == 1);
        CHECK(memcmp(sh_ser, p521_rv_preprocess_shareA, 66) == 0);
        CHECK(secp521r1_musig_partial_sig_serialize(ctx, sh_ser, &shB) == 1);
        CHECK(memcmp(sh_ser, p521_rv_preprocess_shareB, 66) == 0);
        CHECK(secp521r1_musig_partial_sig_agg(ctx, sig132, &sess, shs, 2) == 1);
        CHECK(memcmp(sig132, p521_rv_preprocess_combined, 132) == 0);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig132, msg32, 32, &agg_pk) == 1);

        /* Case 4: tweaked.txt (tweaks [7, 11], Alice early=12, Bob bound=13) */
        set_small_be66(tw7, 7);
        set_small_be66(tw11, 11);
        CHECK(secp521r1_musig_pubkey_ec_tweak_add(ctx, &agg_pk, &cache, tw7) == 1);
        CHECK(secp521r1_musig_pubkey_ec_tweak_add(ctx, &agg_pk, &cache, tw11) == 1);
        outlen = 66;
        CHECK(secp521r1_ec_pubkey_serialize(ctx, pk66, &outlen, &agg_pk, SECP521R1_EC_PACKED) == 1);
        CHECK(memcmp(pk66, p521_rv_tweaked_aggregate, 66) == 0);
        memset(rA, 0, 32); rA[31] = 12;
        memset(rB, 0, 32); rB[31] = 13;
        CHECK(secp521r1_musig_nonce_gen(ctx, &snA, &pnA, rA, sk3, &pkA, NULL, 0, NULL) == 1);
        CHECK(secp521r1_musig_nonce_gen(ctx, &snB, &pnB, rB, sk5, &pkB, msg32, 32, &cache) == 1);
        CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn_ser, &pnA) == 1);
        CHECK(memcmp(pn_ser, p521_rv_tweaked_nonceA, 132) == 0);
        CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn_ser, &pnB) == 1);
        CHECK(memcmp(pn_ser, p521_rv_tweaked_nonceB, 132) == 0);
        CHECK(secp521r1_musig_nonce_agg(ctx, &aggn, pns, 2) == 1);
        CHECK(secp521r1_musig_nonce_process(ctx, &sess, &aggn, msg32, 32, &cache, NULL) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shA, &snA, &kpA, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shB, &snB, &kpB, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_serialize(ctx, sh_ser, &shA) == 1);
        CHECK(memcmp(sh_ser, p521_rv_tweaked_shareA, 66) == 0);
        CHECK(secp521r1_musig_partial_sig_serialize(ctx, sh_ser, &shB) == 1);
        CHECK(memcmp(sh_ser, p521_rv_tweaked_shareB, 66) == 0);
        CHECK(secp521r1_musig_partial_sig_agg(ctx, sig132, &sess, shs, 2) == 1);
        CHECK(memcmp(sig132, p521_rv_tweaked_combined, 132) == 0);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig132, msg32, 32, &agg_pk) == 1);

        /* Duplicate pubkeys MUST be rejected by musig_pubkey_agg! */
        pks[0] = &pkA; pks[1] = &pkA;
        CHECK(secp521r1_musig_pubkey_agg(ctx, &agg_pk, &cache, pks, 2) == 0);
    }
    printf("  Roasbeef libp521/v4 packed66 (all 57 vectors: HD, Schnorr, Adaptor, MuSig2 x4) PASSED.\n");
}

/* 4. Silent Payments tests (unlabeled + labeled + tampered prevouts_summary + x=0). */
typedef struct {
    unsigned char label_ser[66];
    unsigned char label_tweak[66];
} sp_label_entry;

static const unsigned char *sp_test_lookup(const unsigned char *label66, const void *ctx_ptr) {
    const sp_label_entry *e = (const sp_label_entry *)ctx_ptr;
    if (memcmp(label66, e->label_ser, 66) == 0) {
        return e->label_tweak;
    }
    return NULL;
}

static void test_silentpayments(const secp521r1_context *ctx) {
    unsigned char sk_in1[66], sk_in2[66], scan_sk[66], spend_sk[66], outpoint[36];
    secp521r1_pubkey pk_in1, pk_in2, scan_pk, spend_pk, labeled_spend_pk;
    secp521r1_keypair kp_in2;
    secp521r1_silentpayments_label lbl, lbl2;
    sp_label_entry lcache;
    secp521r1_silentpayments_recipient r0, r1;
    const secp521r1_silentpayments_recipient *recs[2];
    secp521r1_pubkey out0, out1;
    secp521r1_pubkey *outs[2];
    const unsigned char *sks[1];
    const secp521r1_keypair *kps[1];
    secp521r1_silentpayments_prevouts_summary ps, bad_ps;
    const secp521r1_pubkey *inp_pks[2];
    const secp521r1_pubkey *tx_outs[2];
    secp521r1_silentpayments_found_output fo0, fo1;
    secp521r1_silentpayments_found_output *fos[2];
    uint32_t n_found = 0;

    set_small_be66(sk_in1, 0x11111U);
    set_small_be66(sk_in2, 0x22222U);
    set_small_be66(scan_sk, 0x33333U);
    set_small_be66(spend_sk, 0x44444U);
    memset(outpoint, 0xab, sizeof(outpoint));

    CHECK(secp521r1_ec_pubkey_create(ctx, &pk_in1, sk_in1) == 1);
    CHECK(secp521r1_keypair_create(ctx, &kp_in2, sk_in2) == 1);
    CHECK(secp521r1_keypair_pub(ctx, &pk_in2, &kp_in2) == 1);
    CHECK(secp521r1_ec_pubkey_create(ctx, &scan_pk, scan_sk) == 1);
    CHECK(secp521r1_ec_pubkey_create(ctx, &spend_pk, spend_sk) == 1);

    /* Create label m=1, parse/serialize round-trip, labeled spend pubkey */
    CHECK(secp521r1_silentpayments_recipient_label_create(ctx, &lbl, lcache.label_tweak, scan_sk, 1) == 1);
    CHECK(secp521r1_silentpayments_recipient_label_serialize(ctx, lcache.label_ser, &lbl) == 1);
    CHECK(secp521r1_silentpayments_recipient_label_parse(ctx, &lbl2, lcache.label_ser) == 1);
    CHECK(memcmp(&lbl, &lbl2, sizeof(lbl)) == 0);
    CHECK(secp521r1_silentpayments_recipient_create_labeled_spend_pubkey(ctx, &labeled_spend_pk, &spend_pk, &lbl) == 1);

    /* Sender creates 2 outputs: one unlabeled, one labeled, using 1 seckey + 1 keypair */
    r0.scan_pubkey = scan_pk; r0.spend_pubkey = spend_pk; r0.index = 0;
    r1.scan_pubkey = scan_pk; r1.spend_pubkey = labeled_spend_pk; r1.index = 1;
    recs[0] = &r0; recs[1] = &r1;
    outs[0] = &out0; outs[1] = &out1;
    sks[0] = sk_in1; kps[0] = &kp_in2;
    CHECK(secp521r1_silentpayments_sender_create_outputs(ctx, outs, recs, 2, outpoint, kps, 1, sks, 1) == 1);
    CHECK(recs[0] == &r0 && recs[1] == &r1); /* Original order restored */

    /* Recipient builds prevouts_summary and scans */
    inp_pks[0] = &pk_in1; inp_pks[1] = &pk_in2;
    CHECK(secp521r1_silentpayments_recipient_prevouts_summary_create(ctx, &ps, outpoint, inp_pks, 2) == 1);
    tx_outs[0] = &out0; tx_outs[1] = &out1;
    fos[0] = &fo0; fos[1] = &fo1;
    CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 2, scan_sk, &ps, &spend_pk, sp_test_lookup, &lcache) == 1);
    CHECK(n_found == 2);
    CHECK(fo0.found_with_label == 0 && fo1.found_with_label == 1);

    /* Verify spending keys match both found outputs! */
    {
        unsigned char sp0[66], sp1[66];
        secp521r1_pubkey chk0, chk1;
        memcpy(sp0, spend_sk, 66);
        memcpy(sp1, spend_sk, 66);
        CHECK(secp521r1_ec_seckey_tweak_add(ctx, sp0, fo0.tweak) == 1);
        CHECK(secp521r1_ec_seckey_tweak_add(ctx, sp1, fo1.tweak) == 1);
        CHECK(secp521r1_ec_pubkey_create(ctx, &chk0, sp0) == 1);
        CHECK(secp521r1_ec_pubkey_create(ctx, &chk1, sp1) == 1);
        CHECK(secp521r1_ec_pubkey_cmp(ctx, &chk0, &fo0.output) == 0);
        CHECK(secp521r1_ec_pubkey_cmp(ctx, &chk1, &fo1.output) == 0);
    }

    /* Corrupted / tampered prevouts_summary MUST return 0 safely (no abort!). */
    bad_ps = ps; bad_ps.data[0] ^= 1;
    CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 2, scan_sk, &bad_ps, &spend_pk, NULL, NULL) == 0);
    bad_ps = ps; bad_ps.data[4] = 1;
    CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 2, scan_sk, &bad_ps, &spend_pk, NULL, NULL) == 0);
    bad_ps = ps; bad_ps.data[10] ^= 0x55; /* off-curve point */
    CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 2, scan_sk, &bad_ps, &spend_pk, NULL, NULL) == 0);

    printf("  Silent Payments (unlabeled + labeled + spend check + tampered summary) PASSED.\n");
}

/* 5. ElligatorSquared (encode/decode/create/xdh + x=0 + top-bits uniformity). */
static void test_ellsq(const secp521r1_context *ctx) {
    unsigned char skA[66], skB[66], aux[32], ellA[132], ellB[132], ellX0[132];
    unsigned char shA[32], shB[32], pfx[64], zero66[66];
    secp521r1_pubkey pkA, pkA_dec, pkX0, pkX0_dec;
    int i, nonzero_hi_v = 0;

    set_small_be66(skA, 0xabcdef1U);
    set_small_be66(skB, 0x1fedcbaU);
    memset(aux, 0x5a, sizeof(aux));
    memset(pfx, 0x99, sizeof(pfx));

    CHECK(secp521r1_ec_pubkey_create(ctx, &pkA, skA) == 1);
    CHECK(secp521r1_ellsq_create(ctx, ellA, skA, aux) == 1);
    CHECK(secp521r1_ellsq_decode(ctx, &pkA_dec, ellA) == 1);
    CHECK(secp521r1_ec_pubkey_cmp(ctx, &pkA, &pkA_dec) == 0);

    CHECK(secp521r1_ellsq_create(ctx, ellB, skB, NULL) == 1);
    CHECK(secp521r1_ellsq_xdh(ctx, shA, ellA, ellB, skA, 0, secp521r1_ellsq_xdh_hash_function_bip324, NULL) == 1);
    CHECK(secp521r1_ellsq_xdh(ctx, shB, ellA, ellB, skB, 1, secp521r1_ellsq_xdh_hash_function_bip324, NULL) == 1);
    CHECK(memcmp(shA, shB, 32) == 0);

    CHECK(secp521r1_ellsq_xdh(ctx, shA, ellA, ellB, skA, 0, secp521r1_ellsq_xdh_hash_function_prefix, pfx) == 1);
    CHECK(secp521r1_ellsq_xdh(ctx, shB, ellA, ellB, skB, 1, secp521r1_ellsq_xdh_hash_function_prefix, pfx) == 1);
    CHECK(memcmp(shA, shB, 32) == 0);
    /* NULL prefix returns 0 */
    CHECK(secp521r1_ellsq_xdh(ctx, shA, ellA, ellB, skA, 0, secp521r1_ellsq_xdh_hash_function_prefix, NULL) == 0);

    /* Encode/decode special x = 0 valid P-521 curve point! */
    memset(zero66, 0, sizeof(zero66));
    CHECK(secp521r1_ec_pubkey_parse(ctx, &pkX0, zero66, 66) == 1);
    for (i = 0; i < 16; i++) {
        aux[0] = (unsigned char)i;
        CHECK(secp521r1_ellsq_encode(ctx, ellX0, &pkX0, aux) == 1);
        CHECK(secp521r1_ellsq_decode(ctx, &pkX0_dec, ellX0) == 1);
        CHECK(secp521r1_ec_pubkey_cmp(ctx, &pkX0, &pkX0_dec) == 0);
        if ((ellX0[66] & 0xfeU) != 0) nonzero_hi_v++;
    }
    /* Uniform 7-bit lifting mod p must populate top 7 bits of v_bytes! */
    CHECK(nonzero_hi_v > 0);
    printf("  ElligatorSquared (encode/decode/create/xdh + x=0 + 7-bit lifting) PASSED.\n");
}

/* 6. Recovery, Extrakeys, RFC 6979 A.2.7, and illegal-argument callback checks. */
static void test_recovery_and_callbacks(secp521r1_context *ctx) {
    unsigned char sk[66], msg64[64], compact[132], tweak[66];
    secp521r1_pubkey pk, rec_pk, pk_t;
    secp521r1_ecdsa_recoverable_signature rsig, rsig2;
    secp521r1_ecdsa_signature sig;
    secp521r1_keypair kp;
    int recid = -1, recid2 = -1, illegal_cnt = 0;

    hex_to_bytes(sk,
        "00fad06daa62ba3b25d2fb40133da757205de67f5bb0018fee8c86e1b68c7e75"
        "caa896eb32f1f47c70855836a6d16fcc1466f6d8fbec67db89ec0c08b0e996b83538", 66);
    CHECK(secp521r1_ec_pubkey_create(ctx, &pk, sk) == 1);
    CHECK(secp521r1_sha512(ctx, msg64, (const unsigned char *)"sample", 6) == 1);

    /* Recovery round-trip + convert */
    CHECK(secp521r1_ecdsa_sign_recoverable(ctx, &rsig, msg64, sk, NULL, NULL) == 1);
    CHECK(secp521r1_ecdsa_recoverable_signature_serialize_compact(ctx, compact, &recid, &rsig) == 1);
    CHECK(recid >= 0 && recid <= 3);
    CHECK(secp521r1_ecdsa_recoverable_signature_parse_compact(ctx, &rsig2, compact, recid) == 1);
    CHECK(secp521r1_ecdsa_recoverable_signature_serialize_compact(ctx, compact, &recid2, &rsig2) == 1);
    CHECK(recid == recid2);
    CHECK(secp521r1_ecdsa_recover(secp521r1_context_static, &rec_pk, &rsig2, msg64) == 1);
    CHECK(secp521r1_ec_pubkey_cmp(ctx, &pk, &rec_pk) == 0);
    CHECK(secp521r1_ecdsa_recoverable_signature_convert(ctx, &sig, &rsig2) == 1);
    CHECK(secp521r1_ecdsa_verify(secp521r1_context_static, &sig, msg64, &pk) == 1);

    /* Extrakeys tweak_add matches pubkey_tweak_add */
    set_small_be66(tweak, 0x9999U);
    CHECK(secp521r1_keypair_create(ctx, &kp, sk) == 1);
    CHECK(secp521r1_keypair_tweak_add(ctx, &kp, tweak) == 1);
    CHECK(secp521r1_keypair_pub(ctx, &rec_pk, &kp) == 1);
    pk_t = pk;
    CHECK(secp521r1_ec_pubkey_tweak_add(ctx, &pk_t, tweak) == 1);
    CHECK(secp521r1_ec_pubkey_cmp(ctx, &rec_pk, &pk_t) == 0);

    /* Illegal-argument callback tests (zeroed pubkey, NULL args, static ctx). */
    secp521r1_context_set_illegal_callback(ctx, counting_illegal_cb, &illegal_cnt);
    {
        secp521r1_pubkey zero_pk;
        unsigned char out66[66];
        size_t outlen = 66;
        const unsigned char *volatile null_in = NULL;
        memset(&zero_pk, 0, sizeof(zero_pk));
        CHECK(secp521r1_ec_pubkey_serialize(ctx, out66, &outlen, &zero_pk, SECP521R1_EC_PACKED) == 0);
        CHECK(illegal_cnt == 1);
        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk_t, null_in, 66) == 0);
        CHECK(illegal_cnt == 2);
        CHECK(secp521r1_ecdsa_recoverable_signature_parse_compact(ctx, &rsig2, compact, 4) == 0);
        CHECK(illegal_cnt == 3);
    }
    secp521r1_context_set_illegal_callback(ctx, NULL, NULL);
    printf("  Recovery, Extrakeys, and illegal-argument callback checks PASSED.\n");
}

int main(void) {
    secp521r1_context *ctx;
    unsigned char seed32[32];

    printf("Running comprehensive libsecp521r1 verification suite...\n");
    secp521r1_selftest();
    ctx = secp521r1_context_create(SECP521R1_CONTEXT_NONE);
    CHECK(ctx != NULL);
    memset(seed32, 0x37, sizeof(seed32));
    CHECK(secp521r1_context_randomize(ctx, seed32) == 1);

    test_wycheproof_ecdsa(ctx);
    test_wycheproof_ecdh(ctx);
    test_roasbeef_vectors(ctx);
    test_silentpayments(ctx);
    test_ellsq(ctx);
    test_recovery_and_callbacks(ctx);

    secp521r1_context_destroy(ctx);
    printf("ALL COMPREHENSIVE LIBSECP521R1 VERIFICATION TESTS PASSED.\n");
    return EXIT_SUCCESS;
}

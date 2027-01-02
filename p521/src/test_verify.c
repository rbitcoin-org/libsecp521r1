/***********************************************************************
 * Copyright (c) 2026 libsecp521r1 contributors                        *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

/* Comprehensive public-API, Wycheproof (542 ECDSA + 318 P1363 + 662 ECDH),
 * RFC 6979 A.2.7, bip-schnorr-secp521r1 (103 Schnorr + 13 point vectors),
 * HD, Adaptor, MuSig2, Silent Payments, ElligatorSquared, Recovery, Extrakeys,
 * x=0 point, and illegal-argument callback verification suite. */

#include <stdio.h>
#include <stdint.h>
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
#include "testdata/wycheproof_ecdsa_p1363.h"
#include "testdata/wycheproof_ecdh.h"
#include "testdata/schnorr_vectors.h"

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

/* Stand-alone SHAKE256 reference used only to build expected digests for the
 * zero-length frame known-answer test below. */
static uint64_t kat_rol64(uint64_t x, unsigned int s) {
    return (x << s) | (x >> (64U - s));
}

static void kat_keccak_f1600(uint64_t st[25]) {
    static const uint64_t rc[24] = {
        0x0000000000000001ULL, 0x0000000000008082ULL, 0x800000000000808aULL, 0x8000000080008000ULL,
        0x000000000000808bULL, 0x0000000080000001ULL, 0x8000000080008081ULL, 0x8000000000008009ULL,
        0x000000000000008aULL, 0x0000000000000088ULL, 0x0000000080008009ULL, 0x000000008000000aULL,
        0x000000008000808bULL, 0x800000000000008bULL, 0x8000000000008089ULL, 0x8000000000008003ULL,
        0x8000000000008002ULL, 0x8000000000000080ULL, 0x000000000000800aULL, 0x800000008000000aULL,
        0x8000000080008081ULL, 0x8000000000008080ULL, 0x0000000080000001ULL, 0x8000000080008008ULL
    };
    static const unsigned char rot[24] = {
        1,  3,  6,  10, 15, 21, 28, 36, 45, 55, 2,  14,
        27, 41, 56, 8,  25, 43, 62, 18, 39, 61, 20, 44
    };
    static const unsigned char piln[24] = {
        10, 7,  11, 17, 18, 3, 5,  16, 8,  21, 24, 4,
        15, 23, 19, 13, 12, 2, 20, 14, 22, 9,  6,  1
    };
    int round, i, j;
    uint64_t bc[5], t;

    for (round = 0; round < 24; round++) {
        for (i = 0; i < 5; i++) {
            bc[i] = st[i] ^ st[i + 5] ^ st[i + 10] ^ st[i + 15] ^ st[i + 20];
        }
        for (i = 0; i < 5; i++) {
            t = bc[(i + 4) % 5] ^ kat_rol64(bc[(i + 1) % 5], 1);
            for (j = 0; j < 25; j += 5) {
                st[j + i] ^= t;
            }
        }
        t = st[1];
        for (i = 0; i < 24; i++) {
            j = (int)piln[i];
            bc[0] = st[j];
            st[j] = kat_rol64(t, (unsigned int)rot[i]);
            t = bc[0];
        }
        for (j = 0; j < 25; j += 5) {
            for (i = 0; i < 5; i++) bc[i] = st[j + i];
            for (i = 0; i < 5; i++) {
                st[j + i] ^= (~bc[(i + 1) % 5]) & bc[(i + 2) % 5];
            }
        }
        st[0] ^= rc[round];
    }
}

static void kat_shake256(unsigned char *out, size_t outlen, const unsigned char *in, size_t inlen) {
    uint64_t s[25];
    size_t i, pos = 0;
    memset(s, 0, sizeof(s));
    for (i = 0; i < inlen; i++) {
        s[pos >> 3] ^= ((uint64_t)in[i]) << ((pos & 7U) << 3);
        pos++;
        if (pos == 136) {
            kat_keccak_f1600(s);
            pos = 0;
        }
    }
    s[pos >> 3] ^= ((uint64_t)0x1fU) << ((pos & 7U) << 3);
    s[16] ^= ((uint64_t)0x80U) << 56;
    kat_keccak_f1600(s);
    pos = 0;
    for (i = 0; i < outlen; i++) {
        if (pos == 136) {
            kat_keccak_f1600(s);
            pos = 0;
        }
        out[i] = (unsigned char)((s[pos >> 3] >> ((pos & 7U) << 3)) & 0xffU);
        pos++;
    }
}

/* Writes F(d) = U64_BE(len) || d, or nothing when emit == 0. Returns bytes written. */
static size_t kat_frame(unsigned char *p, const unsigned char *d, size_t len, int emit) {
    int i;
    if (!emit) return 0;
    for (i = 0; i < 8; i++) {
        p[i] = (unsigned char)(((uint64_t)len) >> (56 - 8 * i));
    }
    if (len > 0) memcpy(p + 8, d, len);
    return 8 + len;
}

static void kat_expected(unsigned char *out, size_t outlen, const unsigned char *tag, size_t taglen,
                         const unsigned char *msg, size_t msglen, int emit_tag, int emit_msg) {
    unsigned char buf[128];
    size_t n = 0;
    int i;
    n += kat_frame(buf + n, (const unsigned char *)"libp521/v4", 10, 1);
    n += kat_frame(buf + n, (const unsigned char *)"SHAKE256", 8, 1);
    n += kat_frame(buf + n, tag, taglen, emit_tag);
    for (i = 0; i < 8; i++) {
        buf[n + (size_t)i] = (unsigned char)(((uint64_t)outlen) >> (56 - 8 * i));
    }
    n += 8;
    n += kat_frame(buf + n, msg, msglen, emit_msg);
    kat_shake256(out, outlen, buf, n);
}

/* Zero-length frames: eight zero bytes, distinct from an omitted frame, and
 * independent of whether the zero-length pointer is NULL. */
static void test_zero_length_frames(const secp521r1_context *ctx) {
    const unsigned char dummy[1] = { 0x5a };
    const unsigned char t[1] = { 't' };
    const unsigned char m[1] = { 'm' };
    unsigned char frame[16], api_null[32], api_ptr[32], ref[32], ref_omit[32];
    size_t i;
    int c;

    memset(frame, 0xff, sizeof(frame));
    CHECK(kat_frame(frame, NULL, 0, 1) == 8);
    for (i = 0; i < 8; i++) CHECK(frame[i] == 0);
    CHECK(frame[8] == 0xff);

    for (c = 0; c < 4; c++) {
        int te = c & 1;
        int me = c >> 1;
        size_t taglen = te ? 0 : 1;
        size_t msglen = me ? 0 : 1;

        CHECK(secp521r1_tagged_shake256(ctx, api_null, 32, te ? NULL : t, taglen, me ? NULL : m, msglen) == 1);
        CHECK(secp521r1_tagged_shake256(ctx, api_ptr, 32, te ? dummy : t, taglen, me ? dummy : m, msglen) == 1);
        kat_expected(ref, 32, t, taglen, m, msglen, 1, 1);
        CHECK(memcmp(api_null, ref, 32) == 0);
        CHECK(memcmp(api_ptr, ref, 32) == 0);
        CHECK(memcmp(api_null, api_ptr, 32) == 0);

        if (te) {
            kat_expected(ref_omit, 32, t, taglen, m, msglen, 0, 1);
            CHECK(memcmp(api_null, ref_omit, 32) != 0);
        }
        if (me) {
            kat_expected(ref_omit, 32, t, taglen, m, msglen, 1, 0);
            CHECK(memcmp(api_null, ref_omit, 32) != 0);
        }
    }
    printf("  Zero-length libp521/v4 frame known-answer checks PASSED.\n");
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

/* 1b. Wycheproof P-521 ECDSA SHA-512 P1363 compact (all 318 vectors). */
static void test_wycheproof_ecdsa_p1363(const secp521r1_context *ctx) {
    size_t i;
    size_t n = sizeof(p521_wp_p1363_vecs) / sizeof(p521_wp_p1363_vecs[0]);
    int n_valid = 0, n_invalid = 0, n_highs = 0;

    for (i = 0; i < n; i++) {
        const p521_wp_p1363_vec *v = &p521_wp_p1363_vecs[i];
        secp521r1_pubkey pk;
        secp521r1_ecdsa_signature sig, norm;
        unsigned char msg_hash[64], ser132[132];
        int parsed, was_high, verified;

        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk, &p521_wp_p1363_pubs[v->pub_idx * 133U], 133) == 1);
        CHECK(secp521r1_sha512(ctx, msg_hash, &p521_wp_p1363_msgs[v->msg_off], v->msg_len) == 1);

        if (v->sig_len != 132U) {
            CHECK(v->valid == 0);
            n_invalid++;
            continue;
        }
        parsed = secp521r1_ecdsa_signature_parse_compact(ctx, &sig, &p521_wp_p1363_sigs[v->sig_off]);
        if (!parsed) {
            CHECK(v->valid == 0);
            n_invalid++;
            continue;
        }
        was_high = secp521r1_ecdsa_signature_normalize(ctx, &norm, &sig);
        if (was_high) {
            CHECK(secp521r1_ecdsa_verify(ctx, &sig, msg_hash, &pk) == 0);
            n_highs++;
        }
        verified = secp521r1_ecdsa_verify(ctx, &norm, msg_hash, &pk);
        if (v->valid) {
            CHECK(verified == 1);
            CHECK(secp521r1_ecdsa_signature_serialize_compact(ctx, ser132, &sig) == 1);
            CHECK(memcmp(ser132, &p521_wp_p1363_sigs[v->sig_off], 132) == 0);
            n_valid++;
        } else {
            CHECK(verified == 0);
            n_invalid++;
        }
    }
    printf("  Wycheproof ECDSA P1363 compact: %d valid (%d high-s normalized), %d invalid PASSED.\n",
           n_valid, n_highs, n_invalid);
}

/* 1c. Deterministic ECDSA nonce-retry and s == 0 edge-case test
 * (adapted from tests/sign_retry.c in earonesty/libsecp521r1,
 * Copyright (c) 2026 Erik Aronesty, MIT license; see
 * p521/LICENSES/earonesty-libsecp521r1-MIT.txt). */
typedef struct {
    unsigned char candidates[6][66];
    unsigned int first;
    unsigned int calls;
    unsigned int stop_at;
} retry_nonce_fixture;

static int retry_nonce_cb(unsigned char *nonce66, const unsigned char *msg64,
                          const unsigned char *key66, const unsigned char *algo16,
                          void *data, unsigned int attempt) {
    retry_nonce_fixture *f = (retry_nonce_fixture *)data;
    (void)msg64; (void)key66; (void)algo16;
    CHECK(attempt == f->calls);
    f->calls++;
    if (attempt == f->stop_at) {
        memset(nonce66, 0xff, 66);
        return 0;
    }
    CHECK(f->first + attempt < 6U);
    memcpy(nonce66, f->candidates[f->first + attempt], 66);
    return 1;
}

/* ECDSA nonce-retry test (including forced s == 0 retry); methodology inspired
 * by earonesty/libsecp521r1 (Copyright (c) 2026 Erik Aronesty, MIT license;
 * see p521/LICENSES/earonesty-libsecp521r1-MIT.txt). */
static void test_ecdsa_nonce_retry(const secp521r1_context *ctx) {
    retry_nonce_fixture fx;
    unsigned char d_zero_s[66], msg1[64], c_exp[132], c_got[132], z133[133];
    secp521r1_pubkey pk, rec_pk;
    secp521r1_ecdsa_signature sig_exp, sig_got;
    secp521r1_ecdsa_recoverable_signature rsig_exp, rsig_got;
    int recid_exp = -1, recid_got = -1;

    /* For msg = 1 and k = 1, r = x(G) mod n, so d = -x(G)^(-1) mod n forces
     * r*d + 1 == 0 (mod n) -> exact s == 0, requiring a nonce retry. */
    hex_to_bytes(d_zero_s,
        "0165ab924292d7b69d02632a0b046dff9d7885efe248d11c926f24faa85eb5db"
        "3f9bbfb34b744e0804eb17fb5f67f32cc13484845566a8f433a522e571201164ccac", 66);
    memset(msg1, 0, sizeof(msg1));
    msg1[63] = 1;
    memset(z133, 0, sizeof(z133));

    /* Candidate sequence: 0, 0xff^66, exact n, n+1, k=1 (forces s==0!), k=2 (valid). */
    memset(fx.candidates[0], 0x00, 66);
    memset(fx.candidates[1], 0xff, 66);
    hex_to_bytes(fx.candidates[2],
        "01ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"
        "fffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409", 66);
    memcpy(fx.candidates[3], fx.candidates[2], 66);
    fx.candidates[3][65] += 1;
    set_small_be66(fx.candidates[4], 1U);
    set_small_be66(fx.candidates[5], 2U);

    CHECK(secp521r1_ec_pubkey_create(ctx, &pk, d_zero_s) == 1);

    /* Direct k=2 reference signature and recoverable signature. */
    fx.first = 5; fx.calls = 0; fx.stop_at = 6;
    CHECK(secp521r1_ecdsa_sign(ctx, &sig_exp, msg1, d_zero_s, retry_nonce_cb, &fx) == 1);
    CHECK(fx.calls == 1U);
    fx.first = 5; fx.calls = 0; fx.stop_at = 6;
    CHECK(secp521r1_ecdsa_sign_recoverable(ctx, &rsig_exp, msg1, d_zero_s, retry_nonce_cb, &fx) == 1);
    CHECK(fx.calls == 1U);
    CHECK(secp521r1_ecdsa_signature_serialize_compact(ctx, c_exp, &sig_exp) == 1);
    CHECK(secp521r1_ecdsa_recoverable_signature_serialize_compact(ctx, c_got, &recid_exp, &rsig_exp) == 1);
    CHECK(memcmp(c_exp, c_got, 132) == 0);

    /* Full retry chain: 0 -> 0xff^66 -> n -> n+1 -> k=1 (s==0) -> k=2 (succeeds!). */
    fx.first = 0; fx.calls = 0; fx.stop_at = 6;
    CHECK(secp521r1_ecdsa_sign(ctx, &sig_got, msg1, d_zero_s, retry_nonce_cb, &fx) == 1);
    CHECK(fx.calls == 6U);
    CHECK(secp521r1_ecdsa_signature_serialize_compact(ctx, c_got, &sig_got) == 1);
    CHECK(memcmp(c_exp, c_got, 132) == 0);
    CHECK(secp521r1_ecdsa_verify(ctx, &sig_got, msg1, &pk) == 1);

    fx.first = 0; fx.calls = 0; fx.stop_at = 6;
    CHECK(secp521r1_ecdsa_sign_recoverable(ctx, &rsig_got, msg1, d_zero_s, retry_nonce_cb, &fx) == 1);
    CHECK(fx.calls == 6U);
    CHECK(secp521r1_ecdsa_recoverable_signature_serialize_compact(ctx, c_got, &recid_got, &rsig_got) == 1);
    CHECK(recid_got == recid_exp && memcmp(c_exp, c_got, 132) == 0);
    CHECK(secp521r1_ecdsa_recover(ctx, &rec_pk, &rsig_got, msg1) == 1);
    CHECK(secp521r1_ec_pubkey_cmp(ctx, &rec_pk, &pk) == 0);

    /* Nonce callback returning 0 after s==0 retry MUST fail and zero outputs. */
    memset(&sig_got, 0x55, sizeof(sig_got));
    memset(&rsig_got, 0x55, sizeof(rsig_got));
    fx.first = 4; fx.calls = 0; fx.stop_at = 1;
    CHECK(secp521r1_ecdsa_sign(ctx, &sig_got, msg1, d_zero_s, retry_nonce_cb, &fx) == 0);
    CHECK(fx.calls == 2U && memcmp(sig_got.data, z133, 132) == 0);
    fx.first = 4; fx.calls = 0; fx.stop_at = 1;
    CHECK(secp521r1_ecdsa_sign_recoverable(ctx, &rsig_got, msg1, d_zero_s, retry_nonce_cb, &fx) == 0);
    CHECK(fx.calls == 2U && memcmp(rsig_got.data, z133, 133) == 0);

    printf("  ECDSA nonce-retry & s == 0 edge-case checks PASSED.\n");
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
    /* Also verify default SHAKE256 and SHA-512 ECDH symmetry + typed packed66 KATs. */
    {
        unsigned char sk1[66], sk2[66], sh1[32], sh2[32], s1[64], s2[64];
        unsigned char want_shake[32], want_sha512[64];
        secp521r1_pubkey pk1, pk2;
        hex_to_bytes(want_shake, "42e8ae50783bfe68a0dab4c8499014a8187c3ae9efb640d9f6ec6f9d45c1cf83", 32);
        hex_to_bytes(want_sha512,
            "b599748d1c8efeb9fdbe837aaddc2faa4172660645eb16d1c5a4087cc1601efe"
            "934f53ed9de77b1ae44d020c816a816f802a87a6fed7687ae2184b6c00c469f7", 64);
        set_small_be66(sk1, 0x1234567U);
        set_small_be66(sk2, 0x7654321U);
        CHECK(secp521r1_ec_pubkey_create(ctx, &pk1, sk1) == 1);
        CHECK(secp521r1_ec_pubkey_create(ctx, &pk2, sk2) == 1);
        CHECK(secp521r1_ecdh(ctx, sh1, &pk2, sk1, NULL, NULL) == 1);
        CHECK(secp521r1_ecdh(ctx, sh2, &pk1, sk2, NULL, NULL) == 1);
        CHECK(memcmp(sh1, sh2, 32) == 0);
        CHECK(memcmp(sh1, want_shake, 32) == 0);
        CHECK(secp521r1_ecdh(ctx, s1, &pk2, sk1, secp521r1_ecdh_hash_function_sha512, NULL) == 1);
        CHECK(secp521r1_ecdh(ctx, s2, &pk1, sk2, secp521r1_ecdh_hash_function_sha512, NULL) == 1);
        CHECK(memcmp(s1, s2, 64) == 0);
        CHECK(memcmp(s1, want_sha512, 64) == 0);
        CHECK(memcmp(sh1, s1, 32) != 0);
    }
    printf("  Wycheproof ECDH: %d valid, %d invalid PASSED.\n", n_valid, n_invalid);
}

/* 3. bip-schnorr-secp521r1 Schnorr (103 vectors) & Point (13 vectors) + typed seckey +
 *    extraparams/custom nonce + xSHA256 length guard + HD + Adaptor + MuSig2 round-trips. */
static int test_custom_zero_nonce_cb(unsigned char *nonce66, const unsigned char *msg, size_t msglen,
                                     const unsigned char *key66, const unsigned char *pk66,
                                     const unsigned char *algo, size_t algolen, void *data) {
    (void)msg; (void)msglen; (void)key66; (void)pk66; (void)algo; (void)algolen; (void)data;
    memset(nonce66, 0, 66);
    return 1;
}

static int test_custom_fixed_nonce_cb(unsigned char *nonce66, const unsigned char *msg, size_t msglen,
                                      const unsigned char *key66, const unsigned char *pk66,
                                      const unsigned char *algo, size_t algolen, void *data) {
    (void)msg; (void)msglen; (void)key66; (void)pk66; (void)algo; (void)algolen;
    memcpy(nonce66, data, 66);
    return 1;
}

static void test_schnorr_vectors(const secp521r1_context *ctx) {
    size_t i;
    size_t n_sig = sizeof(p521_schnorr_sig_vectors) / sizeof(p521_schnorr_sig_vectors[0]);
    size_t n_pt = sizeof(p521_schnorr_point_vectors) / sizeof(p521_schnorr_point_vectors[0]);
    int n_sign_ok = 0, n_ver_ok = 0, n_bad_sk = 0, n_pt_ok = 0, n_pt_bad = 0;

    /* 3a. All 13 bip-schnorr-secp521r1 point encoding vectors. */
    for (i = 0; i < n_pt; i++) {
        const p521_schnorr_point_vector *v = &p521_schnorr_point_vectors[i];
        secp521r1_pubkey pk;
        unsigned char ser66[66], uncomp[133];
        size_t l66 = 66, l133 = 133;
        int parsed = secp521r1_ec_pubkey_parse(ctx, &pk, v->enc66, 66);
        CHECK(parsed == v->valid);
        if (v->valid) {
            CHECK(secp521r1_ec_pubkey_serialize(ctx, ser66, &l66, &pk, SECP521R1_EC_PACKED) == 1 && l66 == 66);
            CHECK(memcmp(ser66, v->enc66, 66) == 0);
            CHECK(secp521r1_ec_pubkey_serialize(ctx, uncomp, &l133, &pk, SECP521R1_EC_UNCOMPRESSED) == 1 && l133 == 133);
            CHECK(memcmp(uncomp + 1, v->x66, 66) == 0);
            CHECK(memcmp(uncomp + 67, v->y66, 66) == 0);
            n_pt_ok++;
        } else {
            n_pt_bad++;
        }
    }

    /* 3b. All 103 bip-schnorr-secp521r1 Schnorr vectors (xSHA256, cSHAKE128, SHAKE128, verify-only, invalid seckey). */
    for (i = 0; i < n_sig; i++) {
        const p521_schnorr_sig_vector *v = &p521_schnorr_sig_vectors[i];
        if (v->has_sk && !v->has_pk) {
            unsigned char raw_sk[66];
            CHECK(secp521r1_ec_seckey_parse_typed(ctx, raw_sk, v->sk66) == 0);
            n_bad_sk++;
            continue;
        }
        if (v->has_sk && v->has_pk) {
            unsigned char raw_sk[66], pk_ser[66], sig_out[131];
            size_t pklen = 66;
            secp521r1_keypair kp;
            secp521r1_pubkey pk;
            secp521r1_schnorrsig_extraparams ep = SECP521R1_SCHNORRSIG_EXTRAPARAMS_INIT;

            CHECK(secp521r1_ec_seckey_parse_typed(ctx, raw_sk, v->sk66) == 1);
            CHECK(secp521r1_keypair_create(ctx, &kp, raw_sk) == 1);
            CHECK(secp521r1_keypair_pub(ctx, &pk, &kp) == 1);
            CHECK(secp521r1_ec_pubkey_serialize(ctx, pk_ser, &pklen, &pk, SECP521R1_EC_PACKED) == 1 && pklen == 66);
            CHECK(memcmp(pk_ser, v->pk66, 66) == 0);

            if (v->cxof == P521_SCHNORR_CXOF_XSHA256) {
                /* Verify default secp521r1_schnorrsig_sign matches xSHA256. */
                CHECK(secp521r1_schnorrsig_sign(ctx, sig_out, v->msg, v->msglen, &kp, v->aux32) == 1);
                CHECK(memcmp(sig_out, v->sig131, 131) == 0);
                ep.noncefp = secp521r1_nonce_function_schnorr_xsha256;
            } else if (v->cxof == P521_SCHNORR_CXOF_CSHAKE128) {
                ep.noncefp = secp521r1_nonce_function_schnorr_cshake128;
            } else {
                CHECK(v->cxof == P521_SCHNORR_CXOF_SHAKE128);
                ep.noncefp = secp521r1_nonce_function_schnorr_shake128;
            }
            ep.ndata = (void *)v->aux32;
            CHECK(secp521r1_schnorrsig_sign_custom(ctx, sig_out, v->msg, v->msglen, &kp, &ep) == 1);
            CHECK(memcmp(sig_out, v->sig131, 131) == 0);
            CHECK(secp521r1_schnorrsig_verify(secp521r1_context_static, sig_out, v->msg, v->msglen, &pk) == 1);
            n_sign_ok++;
        }
        if (v->has_pk && v->sig131 != NULL) {
            secp521r1_pubkey pk;
            int parsed = secp521r1_ec_pubkey_parse(ctx, &pk, v->pk66, 66);
            int vok = parsed ? secp521r1_schnorrsig_verify(secp521r1_context_static, v->sig131, v->msg, v->msglen, &pk) : 0;
            CHECK(vok == v->expected_verify);
            n_ver_ok++;
        }
    }

    /* 3c. Typed seckey codec exhaustive header-byte, aliasing, and range checks. */
    {
        unsigned char sk[66], typed[66], out_sk[66], z66[66];
        unsigned int b0;
        memset(z66, 0, sizeof(z66));
        set_small_be66(sk, 0x12345U);
        CHECK(secp521r1_ec_seckey_serialize_typed(ctx, typed, sk) == 1);
        CHECK(typed[0] == 0x10U);
        /* Aliasing in == out for both serialize and parse. */
        memcpy(out_sk, sk, 66);
        CHECK(secp521r1_ec_seckey_serialize_typed(ctx, out_sk, out_sk) == 1);
        CHECK(memcmp(out_sk, typed, 66) == 0);
        CHECK(secp521r1_ec_seckey_parse_typed(ctx, out_sk, out_sk) == 1);
        CHECK(memcmp(out_sk, sk, 66) == 0);
        /* High bit 520 set -> header byte 0x14. */
        memset(sk, 0, 66);
        sk[0] = 0x01U;
        CHECK(secp521r1_ec_seckey_serialize_typed(ctx, typed, sk) == 1);
        CHECK(typed[0] == 0x14U);
        CHECK(secp521r1_ec_seckey_parse_typed(ctx, out_sk, typed) == 1);
        CHECK(memcmp(out_sk, sk, 66) == 0);
        /* All 256 possible byte-0 values: only 0x10 and 0x14 accepted. */
        for (b0 = 0; b0 < 256; b0++) {
            unsigned char cand[66], dst[66];
            int ok;
            memset(cand, 0, 66);
            cand[0] = (unsigned char)b0;
            cand[65] = 0x07U;
            ok = secp521r1_ec_seckey_parse_typed(ctx, dst, cand);
            if (b0 == 0x10U || b0 == 0x14U) {
                CHECK(ok == 1 && dst[0] == (unsigned char)((b0 >> 2) & 1U) && dst[65] == 0x07U);
            } else {
                CHECK(ok == 0 && memcmp(dst, z66, 66) == 0);
            }
        }
        /* Reject 0 and n even with valid 0x10/0x14 headers. */
        memset(typed, 0, 66);
        typed[0] = 0x10U;
        CHECK(secp521r1_ec_seckey_parse_typed(ctx, out_sk, typed) == 0 && memcmp(out_sk, z66, 66) == 0);
        CHECK(secp521r1_ec_seckey_serialize_typed(ctx, out_sk, z66) == 0 && memcmp(out_sk, z66, 66) == 0);
        hex_to_bytes(typed,
            "14ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"
            "fffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409", 66);
        CHECK(secp521r1_ec_seckey_parse_typed(ctx, out_sk, typed) == 0 && memcmp(out_sk, z66, 66) == 0);
    }

    /* 3d. sign_custom extraparams magic check, custom nonce callbacks (k=0 reject, fixed k match),
     *     and xSHA256 length-limit rejection (msglen >= 2^32 - 132). */
    {
        unsigned char sk[66], pk66[66], sig131[131], sig_def[131], nonce_k[66], msg[4] = { 1, 2, 3, 4 };
        unsigned char dummy_msg[1] = { 0 };
        secp521r1_keypair kp;
        secp521r1_pubkey pk;
        secp521r1_schnorrsig_extraparams ep = SECP521R1_SCHNORRSIG_EXTRAPARAMS_INIT;
        secp521r1_context *tmp_ctx;
        int bad_magic_cnt = 0;
        size_t l66 = 66;

        set_small_be66(sk, 0x42U);
        CHECK(secp521r1_keypair_create(ctx, &kp, sk) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &pk, &kp) == 1);
        CHECK(secp521r1_ec_pubkey_serialize(ctx, pk66, &l66, &pk, SECP521R1_EC_PACKED) == 1);

        /* NULL extraparams and NULL noncefp default to xSHA256 with zero aux. */
        CHECK(secp521r1_schnorrsig_sign(ctx, sig_def, msg, sizeof(msg), &kp, NULL) == 1);
        CHECK(secp521r1_schnorrsig_sign_custom(ctx, sig131, msg, sizeof(msg), &kp, NULL) == 1);
        CHECK(memcmp(sig131, sig_def, 131) == 0);
        CHECK(secp521r1_schnorrsig_sign_custom(ctx, sig131, msg, sizeof(msg), &kp, &ep) == 1);
        CHECK(memcmp(sig131, sig_def, 131) == 0);

        /* Bad magic triggers illegal_callback, zeroes sig131, and returns 0. */
        {
            unsigned char z131[131];
            memset(z131, 0, sizeof(z131));
            memset(sig131, 0xaa, sizeof(sig131));
            tmp_ctx = secp521r1_context_clone(ctx);
            CHECK(tmp_ctx != NULL);
            secp521r1_context_set_illegal_callback(tmp_ctx, counting_illegal_cb, &bad_magic_cnt);
            ep.magic[0] ^= 0xffU;
            CHECK(secp521r1_schnorrsig_sign_custom(tmp_ctx, sig131, msg, sizeof(msg), &kp, &ep) == 0);
            CHECK(bad_magic_cnt == 1);
            CHECK(memcmp(sig131, z131, 131) == 0);
            secp521r1_context_destroy(tmp_ctx);
        }

        /* Custom nonce callback returning k=0 MUST fail and zero sig131. */
        {
            unsigned char z131[131];
            secp521r1_schnorrsig_extraparams ep2 = SECP521R1_SCHNORRSIG_EXTRAPARAMS_INIT;
            memset(z131, 0, sizeof(z131));
            memset(sig131, 0xaa, sizeof(sig131));
            ep2.noncefp = test_custom_zero_nonce_cb;
            CHECK(secp521r1_schnorrsig_sign_custom(ctx, sig131, msg, sizeof(msg), &kp, &ep2) == 0);
            CHECK(memcmp(sig131, z131, 131) == 0);

            /* Fixed valid nonce k=9 succeeds and verifies. */
            set_small_be66(nonce_k, 9U);
            ep2.noncefp = test_custom_fixed_nonce_cb;
            ep2.ndata = nonce_k;
            CHECK(secp521r1_schnorrsig_sign_custom(ctx, sig131, msg, sizeof(msg), &kp, &ep2) == 1);
            CHECK(secp521r1_schnorrsig_verify(ctx, sig131, msg, sizeof(msg), &pk) == 1);
        }

        /* xSHA256 length-limit rejection: total = 66 + 66 + msglen >= 2^32
         * (tested via both nonce callback and public schnorrsig_sign). */
        CHECK(secp521r1_nonce_function_schnorr_xsha256(nonce_k, dummy_msg, (size_t)0xffffffffUL - 131U, sk, pk66, NULL, 0, NULL) == 0);
        {
            unsigned char z131[131];
            memset(z131, 0, sizeof(z131));
            memset(sig131, 0xbb, sizeof(sig131));
            CHECK(secp521r1_schnorrsig_sign(ctx, sig131, dummy_msg, (size_t)0xffffffffUL - 131U, &kp, NULL) == 0);
            CHECK(memcmp(sig131, z131, 131) == 0);
        }
    }

    printf("  bip-schnorr-secp521r1 (%d sign, %d verify, %d bad-sk, %d+%d point vectors) PASSED.\n",
           n_sign_ok, n_ver_ok, n_bad_sk, n_pt_ok, n_pt_bad);
}

/* 3b. End-to-end HD, Adaptor (131B), and MuSig2 protocol round-trips. */
static void test_protocols(const secp521r1_context *ctx) {
    unsigned char seed[64], sk3[66], sk5[66], out146[146], id32[32], pk66[66];
    unsigned char sig131[131], presig131[131], aux32[32];
    size_t i, outlen;

    /* HD derivation round-trip */
    for (i = 0; i < 64; i++) seed[i] = (unsigned char)i;
    {
        secp521r1_hd_xpriv m, h, n, parsed_priv;
        secp521r1_hd_xpub mp, hp, np, np_from_pub, parsed_pub;
        secp521r1_pubkey pk;
        unsigned char sk_out[66];

        /* HD typed codec 0x02 fixed-output KATs + legacy codec 0x01 rejection. */
        {
            unsigned char want[146], want_id[32], legacy[146];
            secp521r1_hd_xpriv bad_legacy;
            CHECK(secp521r1_hd_master(ctx, &m, seed, 64) == 1);
            CHECK(secp521r1_hd_xpriv_serialize(ctx, out146, &m) == 1);
            hex_to_bytes(want,
                "50353231040200000000000000000000f0b42fa7a437084c90d76ca955551dcf"
                "3fb5fb0119f08dda0762c4b3aff626524b8d2f3bd26e3b243ad29f3a2110eb62"
                "0e3f73cab13ef68ff50649bacd57d27300d9bb1e643c48d6073ffa519bca6437"
                "526a53a69eac64fa5ad7555ab4d33c6589c4ebd2e06c84a9b975761dde8503cd"
                "86c79aeceff1529e98697348f6e795dcf0c4", 146);
            CHECK(memcmp(out146, want, 146) == 0);
            /* Legacy codec 0x01 xpriv MUST be rejected cleanly. */
            memcpy(legacy, out146, 146);
            legacy[5] = 0x01U;
            CHECK(secp521r1_hd_xpriv_parse(ctx, &bad_legacy, legacy) == 0);
            CHECK(secp521r1_hd_xpriv_parse(ctx, &parsed_priv, out146) == 1);
            CHECK(memcmp(&parsed_priv, &m, sizeof(m)) == 0);
            CHECK(secp521r1_hd_xpriv_seckey(ctx, sk_out, &m) == 1);
            CHECK(memcmp(sk_out, out146 + 80, 66) == 0);

            CHECK(secp521r1_hd_xpub_from_xpriv(ctx, &mp, &m) == 1);
            CHECK(secp521r1_hd_xpub_serialize(ctx, out146, &mp) == 1);
            hex_to_bytes(want,
                "50353231040201000000000000000000f0b42fa7a437084c90d76ca955551dcf"
                "3fb5fb0119f08dda0762c4b3aff626524b8d2f3bd26e3b243ad29f3a2110eb62"
                "0e3f73cab13ef68ff50649bacd57d2730bbb0774adb684c41c88cfef41eb944e"
                "7235df79a9b41d1945d8b687d17a39fbb727d7f9e7edd18b82e0d6833199f7c7"
                "0f8d02c20c069daebcefbf6335a72d705fb6", 146);
            CHECK(memcmp(out146, want, 146) == 0);
            /* Legacy codec 0x01 xpub MUST be rejected cleanly. */
            {
                secp521r1_hd_xpub bad_legacy_pub;
                memcpy(legacy, out146, 146);
                legacy[5] = 0x01U;
                CHECK(secp521r1_hd_xpub_parse(ctx, &bad_legacy_pub, legacy) == 0);
            }
            CHECK(secp521r1_hd_xpub_parse(ctx, &parsed_pub, out146) == 1);
            CHECK(secp521r1_hd_xpub_pubkey(ctx, &pk, &parsed_pub) == 1);
            CHECK(secp521r1_hd_key_id(ctx, id32, &pk) == 1);
            hex_to_bytes(want_id, "19c63d40f8e5699dc6ac9387746c3be8d37fb19a78460b9664c40b0d413132a9", 32);
            CHECK(memcmp(id32, want_id, 32) == 0);

            CHECK(secp521r1_hd_derive_priv(ctx, &h, &m, (uint32_t)(SECP521R1_HD_HARDENED_BIT | 7U)) == 1);
            CHECK(secp521r1_hd_xpriv_serialize(ctx, out146, &h) == 1);
            hex_to_bytes(want,
                "503532310402000119c63d408000000763a6b6f4d21802615bbec0a7365fd064"
                "12168381f324589414560df46f847926e9b8c1351200b14192c8974be71ec2bc"
                "978ea57fd0beb4076e054a99e5924b9a00044537eeacd252a9e654d4f7ffc405"
                "847eeb64e9db975ac093a74ca054571945b93670000eb76d7c9389a6aad5a504"
                "3aa4965fd01b69d26c72a1a1b5c900df77ad", 146);
            CHECK(memcmp(out146, want, 146) == 0);
            CHECK(secp521r1_hd_xpub_from_xpriv(ctx, &hp, &h) == 1);
            CHECK(secp521r1_hd_xpub_serialize(ctx, out146, &hp) == 1);
            hex_to_bytes(want,
                "503532310402010119c63d408000000763a6b6f4d21802615bbec0a7365fd064"
                "12168381f324589414560df46f847926e9b8c1351200b14192c8974be71ec2bc"
                "978ea57fd0beb4076e054a99e5924b9a083422c0389394466c4d30272cf9e133"
                "97d96046095622c8365e3211098b94398f1b3c9aeb4e881bc77c3bacffeace79"
                "a2c3919765367427bf8e70a679f5106c6d95", 146);
            CHECK(memcmp(out146, want, 146) == 0);
            /* Legacy codec 0x01 xpub MUST be rejected cleanly. */
            {
                secp521r1_hd_xpub bad_legacy_pub;
                memcpy(legacy, out146, 146);
                legacy[5] = 0x01U;
                CHECK(secp521r1_hd_xpub_parse(ctx, &bad_legacy_pub, legacy) == 0);
            }
            CHECK(secp521r1_hd_xpub_parse(ctx, &parsed_pub, out146) == 1);

            CHECK(secp521r1_hd_derive_priv(ctx, &n, &h, 42U) == 1);
            CHECK(secp521r1_hd_xpriv_serialize(ctx, out146, &n) == 1);
            hex_to_bytes(want,
                "503532310402000292f2f29d0000002ac63fa6654148f8fc7da8d8ab7b0ce232"
                "9dbc6d21b2ad7a4903d0fdfdd253520b7fad641aabd319cf843fe919b44b7bd3"
                "42601c11a94ca9b8a7cd30059d522e410079106b295e20b06557fd514b70da5d"
                "9af0c8a92ff90bda9e42a66e09554e7b0e3d02f9273344c176a1244e6036b599"
                "f0d4d6001182f52a81cf6da74920b68a5398", 146);
            CHECK(memcmp(out146, want, 146) == 0);
            CHECK(secp521r1_hd_xpub_from_xpriv(ctx, &np, &n) == 1);
            CHECK(secp521r1_hd_derive_pub(ctx, &np_from_pub, &parsed_pub, 42U) == 1);
            CHECK(memcmp(&np, &np_from_pub, sizeof(np)) == 0);
            CHECK(secp521r1_hd_xpub_serialize(ctx, out146, &np) == 1);
            hex_to_bytes(want,
                "503532310402010292f2f29d0000002ac63fa6654148f8fc7da8d8ab7b0ce232"
                "9dbc6d21b2ad7a4903d0fdfdd253520b7fad641aabd319cf843fe919b44b7bd3"
                "42601c11a94ca9b8a7cd30059d522e41095f7506567a65a556b4764041271ef7"
                "67bf6c06a65af8f81e392066e912e6982d131723c053cbe1b1d2afeac3580435"
                "56fc29b2e6a0c795a18a8424430cdbb9dd57", 146);
            CHECK(memcmp(out146, want, 146) == 0);
            CHECK(secp521r1_hd_derive_pub(ctx, &np_from_pub, &hp, (uint32_t)SECP521R1_HD_HARDENED_BIT) == 0);
        }

        {
            static const uint32_t bidx[4] = { 0x00000000U, 0x7fffffffU, 0x80000000U, 0xffffffffU };
            unsigned char bser[4][146];
            int bi, bj;
            for (bi = 0; bi < 4; bi++) {
                secp521r1_hd_xpriv bc, bc2;
                secp521r1_hd_xpub bcp, bcp_pub;
                unsigned char s1[146], s2[146];
                CHECK(secp521r1_hd_derive_priv(ctx, &bc, &m, bidx[bi]) == 1);
                CHECK(secp521r1_hd_derive_priv(ctx, &bc2, &m, bidx[bi]) == 1);
                CHECK(memcmp(&bc, &bc2, sizeof(bc)) == 0);
                CHECK(secp521r1_hd_xpriv_serialize(ctx, bser[bi], &bc) == 1);
                CHECK(secp521r1_hd_xpub_from_xpriv(ctx, &bcp, &bc) == 1);
                if (bi < 2) {
                    CHECK(secp521r1_hd_derive_pub(ctx, &bcp_pub, &mp, bidx[bi]) == 1);
                    CHECK(secp521r1_hd_xpub_serialize(ctx, s1, &bcp) == 1);
                    CHECK(secp521r1_hd_xpub_serialize(ctx, s2, &bcp_pub) == 1);
                    CHECK(memcmp(s1, s2, 146) == 0);
                } else {
                    CHECK(secp521r1_hd_derive_pub(ctx, &bcp_pub, &mp, bidx[bi]) == 0);
                }
            }
            for (bi = 0; bi < 4; bi++) {
                for (bj = bi + 1; bj < 4; bj++) {
                    CHECK(memcmp(bser[bi], bser[bj], 146) != 0);
                }
            }
        }
    }

    /* 131-byte Schnorr & Adaptor round-trips (even, odd, and G). */
    set_small_be66(sk3, 3);
    set_small_be66(sk5, 5);
    {
        secp521r1_keypair kp3;
        secp521r1_pubkey pk3, tp_even, tp_odd, tp_g;
        unsigned char sk7[66], sk1[66], extracted[66];

        CHECK(secp521r1_keypair_create(ctx, &kp3, sk3) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &pk3, &kp3) == 1);
        memset(aux32, 0, 32); aux32[31] = 4;
        CHECK(secp521r1_schnorrsig_sign(ctx, sig131, (const unsigned char *)"libp521", 7, &kp3, aux32) == 1);
        CHECK(secp521r1_schnorrsig_verify(secp521r1_context_static, sig131, (const unsigned char *)"libp521", 7, &pk3) == 1);
        sig131[130] ^= 1;
        CHECK(secp521r1_schnorrsig_verify(secp521r1_context_static, sig131, (const unsigned char *)"libp521", 7, &pk3) == 0);

        /* Adaptor even (secret = 5) + fixed-output KAT + in-place aliasing */
        {
            unsigned char want_presig[131], alias_buf[131], z131[131], zero_sk[66];
            hex_to_bytes(want_presig,
                "198055d58db5362494798c2e1af9ed7bfafc80205b4c9c0520f5ed8bfb893a06"
                "b6e09c4178d5f9c7069b6851c190d5cecf0cb0d799813c6c192d6c2cfa791448"
                "107b153cc7e090b790c6bdb475b7b717526ee2cf7c9b94909828c2c0c747b221"
                "31ce2983d865927abc95932862272195b6f51ef07bb7e1d6043d28ea4c2fd897"
                "1815b6", 131);
            CHECK(secp521r1_ec_pubkey_create(ctx, &tp_even, sk5) == 1);
            CHECK(secp521r1_adaptor_presign(ctx, presig131, (const unsigned char *)"libp521", 7, &kp3, &tp_even, aux32) == 1);
            CHECK(memcmp(presig131, want_presig, 131) == 0);
            CHECK(secp521r1_adaptor_preverify(ctx, presig131, (const unsigned char *)"libp521", 7, &pk3, &tp_even) == 1);
            CHECK(secp521r1_adaptor_adapt(ctx, sig131, presig131, sk5) == 1);
            CHECK(secp521r1_schnorrsig_verify(ctx, sig131, (const unsigned char *)"libp521", 7, &pk3) == 1);
            CHECK(secp521r1_adaptor_extract(ctx, extracted, sig131, presig131, &tp_even) == 1);
            CHECK(memcmp(extracted, sk5, 66) == 0);
            /* In-place aliasing (sig131 == presig131) on both success and failure. */
            memcpy(alias_buf, presig131, 131);
            CHECK(secp521r1_adaptor_adapt(ctx, alias_buf, alias_buf, sk5) == 1);
            CHECK(memcmp(alias_buf, sig131, 131) == 0);
            memset(zero_sk, 0, sizeof(zero_sk));
            memset(z131, 0, sizeof(z131));
            CHECK(secp521r1_adaptor_adapt(ctx, alias_buf, alias_buf, zero_sk) == 0);
            CHECK(memcmp(alias_buf, z131, 131) == 0);
            /* Mismatched adaptor point or R bit-flip MUST fail extract. */
            sig131[1] ^= 0x01U;
            CHECK(secp521r1_adaptor_extract(ctx, extracted, sig131, presig131, &tp_even) == 0);
        }

        /* Adaptor odd (secret = 7) */
        set_small_be66(sk7, 7);
        CHECK(secp521r1_ec_pubkey_create(ctx, &tp_odd, sk7) == 1);
        CHECK(secp521r1_adaptor_presign(ctx, presig131, (const unsigned char *)"libp521", 7, &kp3, &tp_odd, aux32) == 1);
        CHECK(secp521r1_adaptor_preverify(ctx, presig131, (const unsigned char *)"libp521", 7, &pk3, &tp_odd) == 1);
        CHECK(secp521r1_adaptor_adapt(ctx, sig131, presig131, sk7) == 1);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig131, (const unsigned char *)"libp521", 7, &pk3) == 1);
        CHECK(secp521r1_adaptor_extract(ctx, extracted, sig131, presig131, &tp_odd) == 1);
        CHECK(memcmp(extracted, sk7, 66) == 0);

        /* Adaptor with T = G (secret = 1, even y) */
        set_small_be66(sk1, 1);
        CHECK(secp521r1_ec_pubkey_create(ctx, &tp_g, sk1) == 1);
        outlen = 66;
        CHECK(secp521r1_ec_pubkey_serialize(ctx, pk66, &outlen, &tp_g, SECP521R1_EC_PACKED) == 1);
        CHECK((pk66[0] & 0xfcU) == 0x08U && (pk66[0] & 0x02U) == 0);
        CHECK(secp521r1_adaptor_presign(ctx, presig131, (const unsigned char *)"libp521", 7, &kp3, &tp_g, aux32) == 1);
        CHECK(secp521r1_adaptor_preverify(ctx, presig131, (const unsigned char *)"libp521", 7, &pk3, &tp_g) == 1);
        CHECK(secp521r1_adaptor_adapt(ctx, sig131, presig131, sk1) == 1);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig131, (const unsigned char *)"libp521", 7, &pk3) == 1);
        CHECK(secp521r1_adaptor_extract(ctx, extracted, sig131, presig131, &tp_g) == 1);
        CHECK(memcmp(extracted, sk1, 66) == 0);
    }

    /* MuSig2 round-trips (bound, preprocessed, tweaked/early, duplicate reject, counter + adaptor). */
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
        unsigned char rA[32], rB[32], msg32[32], tw7[66], tw11[66];

        CHECK(secp521r1_keypair_create(ctx, &kpA, sk3) == 1);
        CHECK(secp521r1_keypair_create(ctx, &kpB, sk5) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &pkA, &kpA) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &pkB, &kpB) == 1);
        pks[0] = &pkA; pks[1] = &pkB;

        /* Bound session + session_secrand32 zeroing + secnonce reuse rejection */
        CHECK(secp521r1_musig_pubkey_agg(ctx, &agg_pk, &cache, pks, 2) == 1);
        memset(rA, 0, 32); rA[31] = 6;
        memset(rB, 0, 32); rB[31] = 7;
        CHECK(secp521r1_musig_nonce_gen(ctx, &snA, &pnA, rA, sk3, &pkA, (const unsigned char *)"libp521", 7, &cache) == 1);
        {
            unsigned char zero32[32];
            secp521r1_musig_secnonce sn_bad;
            secp521r1_musig_pubnonce pn_bad;
            memset(zero32, 0, sizeof(zero32));
            CHECK(memcmp(rA, zero32, 32) == 0);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_bad, &pn_bad, rA, sk3, &pkA, (const unsigned char *)"libp521", 7, &cache) == 0);
        }
        CHECK(secp521r1_musig_nonce_gen(ctx, &snB, &pnB, rB, sk5, &pkB, (const unsigned char *)"libp521", 7, &cache) == 1);
        pns[0] = &pnA; pns[1] = &pnB;
        CHECK(secp521r1_musig_nonce_agg(ctx, &aggn, pns, 2) == 1);
        CHECK(secp521r1_musig_nonce_process(ctx, &sess, &aggn, (const unsigned char *)"libp521", 7, &cache, NULL) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shA, &snA, &kpA, &cache, &sess) == 1);
        {
            unsigned char zero_sn[sizeof(snA.data)];
            int reuse_illegal = 0;
            secp521r1_musig_partial_sig dummy_sh;
            secp521r1_context *tmp_ctx = secp521r1_context_clone(ctx);
            memset(zero_sn, 0, sizeof(zero_sn));
            CHECK(memcmp(snA.data, zero_sn, sizeof(snA.data)) == 0);
            CHECK(tmp_ctx != NULL);
            secp521r1_context_set_illegal_callback(tmp_ctx, counting_illegal_cb, &reuse_illegal);
            CHECK(secp521r1_musig_partial_sign(tmp_ctx, &dummy_sh, &snA, &kpA, &cache, &sess) == 0);
            CHECK(reuse_illegal == 1);
            secp521r1_context_destroy(tmp_ctx);
        }
        CHECK(secp521r1_musig_partial_sign(ctx, &shB, &snB, &kpB, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_verify(ctx, &shA, &pnA, &pkA, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_verify(ctx, &shB, &pnB, &pkB, &cache, &sess) == 1);
        shs[0] = &shA; shs[1] = &shB;
        CHECK(secp521r1_musig_partial_sig_agg(ctx, sig131, &sess, shs, 2) == 1);
        {
            unsigned char want_agg[66], want_sig[131], got_agg[66];
            size_t agg_len = 66;
            hex_to_bytes(want_agg,
                "080c211f4c17a4441dfa83b9324ce0796e83f412f412306912c762c62acf3376"
                "edb9381bedb7f35496221bf897b091fb4e05f16a9354381ed8e3b334190097af"
                "2da7", 66);
            hex_to_bytes(want_sig,
                "198421186beae32db8086ef8e6b91200db33c7a9240595481f4092e59a949bd1"
                "394ca5bd00b16dcda664ebc9638e5df1374506544d2cbd4db00b4598517af0bc"
                "33313984f8759c48f7b47840ab01369abfc952c185918478729b3fb459a44a22"
                "9efd70df9260d01e1bc14d6212674682ad955fa7ab28bff436de8db402a528a2"
                "055b3b", 131);
            CHECK(secp521r1_ec_pubkey_serialize(ctx, got_agg, &agg_len, &agg_pk, SECP521R1_EC_PACKED) == 1);
            CHECK(memcmp(got_agg, want_agg, 66) == 0);
            CHECK(memcmp(sig131, want_sig, 131) == 0);
        }
        CHECK(secp521r1_schnorrsig_verify(ctx, sig131, (const unsigned char *)"libp521", 7, &agg_pk) == 1);

        /* Preprocessed */
        memset(msg32, 0, 32); msg32[31] = 1;
        memset(rA, 0, 32); rA[31] = 10;
        memset(rB, 0, 32); rB[31] = 11;
        CHECK(secp521r1_musig_nonce_gen(ctx, &snA, &pnA, rA, sk3, &pkA, NULL, 0, &cache) == 1);
        CHECK(secp521r1_musig_nonce_gen(ctx, &snB, &pnB, rB, sk5, &pkB, NULL, 0, &cache) == 1);
        CHECK(secp521r1_musig_nonce_agg(ctx, &aggn, pns, 2) == 1);
        CHECK(secp521r1_musig_nonce_process(ctx, &sess, &aggn, msg32, 32, &cache, NULL) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shA, &snA, &kpA, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shB, &snB, &kpB, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_agg(ctx, sig131, &sess, shs, 2) == 1);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig131, msg32, 32, &agg_pk) == 1);

        /* Tweaked + early */
        set_small_be66(tw7, 7);
        set_small_be66(tw11, 11);
        CHECK(secp521r1_musig_pubkey_ec_tweak_add(ctx, &agg_pk, &cache, tw7) == 1);
        CHECK(secp521r1_musig_pubkey_ec_tweak_add(ctx, &agg_pk, &cache, tw11) == 1);
        memset(rA, 0, 32); rA[31] = 12;
        memset(rB, 0, 32); rB[31] = 13;
        CHECK(secp521r1_musig_nonce_gen(ctx, &snA, &pnA, rA, sk3, &pkA, NULL, 0, NULL) == 1);
        CHECK(secp521r1_musig_nonce_gen(ctx, &snB, &pnB, rB, sk5, &pkB, msg32, 32, &cache) == 1);
        CHECK(secp521r1_musig_nonce_agg(ctx, &aggn, pns, 2) == 1);
        CHECK(secp521r1_musig_nonce_process(ctx, &sess, &aggn, msg32, 32, &cache, NULL) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shA, &snA, &kpA, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &shB, &snB, &kpB, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_agg(ctx, sig131, &sess, shs, 2) == 1);
        CHECK(secp521r1_schnorrsig_verify(ctx, sig131, msg32, 32, &agg_pk) == 1);

        /* Duplicate pubkeys MUST be rejected by musig_pubkey_agg! */
        pks[0] = &pkA; pks[1] = &pkA;
        CHECK(secp521r1_musig_pubkey_agg(ctx, &agg_pk, &cache, pks, 2) == 0);

        /* nonce_gen_counter + non-NULL adaptor point end-to-end round-trip */
        {
            unsigned char adap_sk[66], extracted[66], extra32[32], presig[131], final_sig[131];
            unsigned char pn1_ser[132], pn2_ser[132];
            secp521r1_pubkey adap_pk;
            secp521r1_musig_secnonce sn_tmp;
            secp521r1_musig_pubnonce pn_tmp;

            pks[0] = &pkA; pks[1] = &pkB;
            CHECK(secp521r1_musig_pubkey_agg(ctx, &agg_pk, &cache, pks, 2) == 1);
            set_small_be66(adap_sk, 0x77777U);
            CHECK(secp521r1_ec_pubkey_create(ctx, &adap_pk, adap_sk) == 1);
            memset(extra32, 0x42, sizeof(extra32));

            CHECK(secp521r1_musig_nonce_gen_counter(ctx, &snA, &pnA, 0ULL, &kpA, msg32, 32, &cache, extra32) == 1);
            CHECK(secp521r1_musig_nonce_gen_counter(ctx, &sn_tmp, &pn_tmp, 1ULL, &kpA, msg32, 32, &cache, extra32) == 1);
            CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn1_ser, &pnA) == 1);
            CHECK(secp521r1_musig_pubnonce_serialize(ctx, pn2_ser, &pn_tmp) == 1);
            CHECK(memcmp(pn1_ser, pn2_ser, 132) != 0);
            CHECK(secp521r1_musig_nonce_gen_counter(ctx, &snB, &pnB, 0ULL, &kpB, msg32, 32, &cache, NULL) == 1);

            pns[0] = &pnA; pns[1] = &pnB;
            CHECK(secp521r1_musig_nonce_agg(ctx, &aggn, pns, 2) == 1);
            CHECK(secp521r1_musig_nonce_process(ctx, &sess, &aggn, msg32, 32, &cache, &adap_pk) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &shA, &snA, &kpA, &cache, &sess) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &shB, &snB, &kpB, &cache, &sess) == 1);
            CHECK(secp521r1_musig_partial_sig_verify(ctx, &shA, &pnA, &pkA, &cache, &sess) == 1);
            CHECK(secp521r1_musig_partial_sig_verify(ctx, &shB, &pnB, &pkB, &cache, &sess) == 1);
            shs[0] = &shA; shs[1] = &shB;
            CHECK(secp521r1_musig_partial_sig_agg(ctx, presig, &sess, shs, 2) == 1);
            CHECK(secp521r1_adaptor_preverify(ctx, presig, msg32, 32, &agg_pk, &adap_pk) == 1);
            CHECK(secp521r1_adaptor_adapt(ctx, final_sig, presig, adap_sk) == 1);
            CHECK(secp521r1_schnorrsig_verify(ctx, final_sig, msg32, 32, &agg_pk) == 1);
            CHECK(secp521r1_adaptor_extract(ctx, extracted, final_sig, presig, &adap_pk) == 1);
            CHECK(memcmp(extracted, adap_sk, 66) == 0);
        }
    }
    test_zero_length_frames(ctx);
    printf("  HD, Adaptor (131B), and MuSig2 protocol round-trips PASSED.\n");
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

    /* Also verify secp521r1_context_static fallback path (ecmult_const_blinded
     * when ecmult_gen_ctx is not built) matches bit-for-bit. */
    {
        secp521r1_silentpayments_found_output sfo0, sfo1;
        secp521r1_silentpayments_found_output *sfos[2];
        uint32_t sn_found = 0;
        sfos[0] = &sfo0; sfos[1] = &sfo1;
        CHECK(secp521r1_silentpayments_recipient_scan_outputs(secp521r1_context_static, sfos, &sn_found, tx_outs, 2, scan_sk, &ps, &spend_pk, sp_test_lookup, &lcache) == 1);
        CHECK(sn_found == 2);
        CHECK(memcmp(&sfo0, &fo0, sizeof(fo0)) == 0);
        CHECK(memcmp(&sfo1, &fo1, sizeof(fo1)) == 0);
    }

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

    /* Verify scanning > RECIPIENT_GROUP_LIMIT (2323) outputs finds a match at index 2323. */
    {
        size_t n_big = (size_t)SECP521R1_SILENTPAYMENTS_RECIPIENT_GROUP_LIMIT + 1;
        const secp521r1_pubkey **big_tx = (const secp521r1_pubkey **)malloc(n_big * sizeof(*big_tx));
        secp521r1_silentpayments_found_output **big_fos = (secp521r1_silentpayments_found_output **)malloc(n_big * sizeof(*big_fos));
        secp521r1_silentpayments_found_output fo_slot;
        size_t bi;
        uint32_t nf_big = 0;
        CHECK(big_tx != NULL && big_fos != NULL);
        for (bi = 0; bi < n_big - 1; bi++) {
            big_tx[bi] = &pk_in1;
            big_fos[bi] = &fo_slot;
        }
        big_tx[n_big - 1] = &out0;
        big_fos[n_big - 1] = &fo_slot;
        CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, big_fos, &nf_big, big_tx, n_big, scan_sk, &ps, &spend_pk, NULL, NULL) == 1);
        CHECK(nf_big == 1);
        CHECK(secp521r1_ec_pubkey_cmp(ctx, &fo_slot.output, &out0) == 0);
        free((void *)big_tx);
        free(big_fos);
    }

    /* Corrupted / tampered prevouts_summary MUST return 0 safely (no abort!). */
    bad_ps = ps; bad_ps.data[0] ^= 1;
    CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 2, scan_sk, &bad_ps, &spend_pk, NULL, NULL) == 0);
    bad_ps = ps; bad_ps.data[4] = 1;
    CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 2, scan_sk, &bad_ps, &spend_pk, NULL, NULL) == 0);
    bad_ps = ps; bad_ps.data[10] ^= 0x55; /* off-curve point */
    CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 2, scan_sk, &bad_ps, &spend_pk, NULL, NULL) == 0);
    bad_ps = ps; bad_ps.data[137] = 0xff; /* overflowing input hash scalar (>= n) */
    CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 2, scan_sk, &bad_ps, &spend_pk, NULL, NULL) == 0);
    bad_ps = ps; memset(&bad_ps.data[137], 0, 66); /* zero input hash scalar */
    CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 2, scan_sk, &bad_ps, &spend_pk, NULL, NULL) == 0);

    /* Error path in sender_create_outputs must still restore original recipients order! */
    {
        unsigned char bad_sk[66];
        const unsigned char *bad_sks[1];
        secp521r1_silentpayments_recipient ra, rb;
        const secp521r1_silentpayments_recipient *ord_recs[2];
        memset(bad_sk, 0, 66);
        bad_sks[0] = bad_sk;
        ra = r1; ra.index = 0;
        rb = r0; rb.index = 1;
        ord_recs[0] = &ra; ord_recs[1] = &rb;
        CHECK(secp521r1_silentpayments_sender_create_outputs(ctx, outs, ord_recs, 2, outpoint, NULL, 0, bad_sks, 1) == 0);
        CHECK(ord_recs[0] == &ra && ord_recs[1] == &rb);
    }

    /* Special x = 0 curve point (0x08 || 0x00^65) as Silent Payments spend/scan pubkey */
    {
        unsigned char x0_66[66];
        secp521r1_pubkey pk_x0, out_x0;
        secp521r1_silentpayments_recipient rec_x0;
        const secp521r1_silentpayments_recipient *recs1[1];
        secp521r1_pubkey *outs1[1];
        memset(x0_66, 0, sizeof(x0_66));
        x0_66[0] = 0x08U;
        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk_x0, x0_66, 66) == 1);
        rec_x0.scan_pubkey = scan_pk;
        rec_x0.spend_pubkey = pk_x0;
        rec_x0.index = 0;
        recs1[0] = &rec_x0;
        outs1[0] = &out_x0;
        CHECK(secp521r1_silentpayments_sender_create_outputs(ctx, outs1, recs1, 1, outpoint, kps, 1, sks, 1) == 1);
        tx_outs[0] = &out_x0;
        CHECK(secp521r1_silentpayments_recipient_scan_outputs(ctx, fos, &n_found, tx_outs, 1, scan_sk, &ps, &pk_x0, NULL, NULL) == 1);
        CHECK(n_found == 1 && secp521r1_ec_pubkey_cmp(ctx, &fo0.output, &out_x0) == 0);
    }

    printf("  Silent Payments (unlabeled + labeled + spend check + x=0 + tampered summary) PASSED.\n");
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
    /* NULL hashfp defaults to secp521r1_ellsq_xdh_hash_function_bip324 */
    {
        unsigned char sh_def[32];
        CHECK(secp521r1_ellsq_xdh(ctx, sh_def, ellA, ellB, skA, 0, NULL, NULL) == 1);
        CHECK(memcmp(sh_def, shA, 32) == 0);
    }

    /* SSWU exceptional inputs: u = 0, u = +1/2 = 2^520, u = -1/2 = 2^520 - 1 (since Z = -4, Z*u^2 = -1) */
    {
        unsigned char exc[132];
        secp521r1_pubkey pk_exc;
        unsigned char ser66[66];
        size_t l66 = 66;
        /* u = 0, v = 0 */
        memset(exc, 0, sizeof(exc));
        CHECK(secp521r1_ellsq_decode(ctx, &pk_exc, exc) == 1);
        CHECK(secp521r1_ec_pubkey_serialize(ctx, ser66, &l66, &pk_exc, SECP521R1_EC_PACKED) == 1);
        /* u = 1/2 = 2^520 (mod 2^521 - 1) -> byte 0 = 0x01, rest 0 */
        memset(exc, 0, sizeof(exc));
        exc[0] = 0x01;
        CHECK(secp521r1_ellsq_decode(ctx, &pk_exc, exc) == 1);
        l66 = 66;
        CHECK(secp521r1_ec_pubkey_serialize(ctx, ser66, &l66, &pk_exc, SECP521R1_EC_PACKED) == 1);
        /* u = -1/2 = 2^520 - 1 -> byte 0 = 0x00, bytes 1..65 = 0xff */
        memset(exc, 0, sizeof(exc));
        memset(exc + 1, 0xff, 65);
        CHECK(secp521r1_ellsq_decode(ctx, &pk_exc, exc) == 1);
        l66 = 66;
        CHECK(secp521r1_ec_pubkey_serialize(ctx, ser66, &l66, &pk_exc, SECP521R1_EC_PACKED) == 1);
    }

    CHECK(secp521r1_ellsq_xdh(ctx, shA, ellA, ellB, skA, 0, secp521r1_ellsq_xdh_hash_function_prefix, pfx) == 1);
    CHECK(secp521r1_ellsq_xdh(ctx, shB, ellA, ellB, skB, 1, secp521r1_ellsq_xdh_hash_function_prefix, pfx) == 1);
    CHECK(memcmp(shA, shB, 32) == 0);
    /* NULL prefix returns 0 */
    CHECK(secp521r1_ellsq_xdh(ctx, shA, ellA, ellB, skA, 0, secp521r1_ellsq_xdh_hash_function_prefix, NULL) == 0);

    /* Encode/decode special x = 0 valid P-521 curve point (0x08 || 0x00^65)! */
    memset(zero66, 0, sizeof(zero66));
    zero66[0] = 0x08U;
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

    /* Extrakeys keypair_sec and tweak_add (matching pubkey_tweak_add) */
    set_small_be66(tweak, 0x9999U);
    CHECK(secp521r1_keypair_create(ctx, &kp, sk) == 1);
    {
        unsigned char sk_out[66];
        memset(sk_out, 0xaa, sizeof(sk_out));
        CHECK(secp521r1_keypair_sec(ctx, sk_out, &kp) == 1);
        CHECK(memcmp(sk_out, sk, 66) == 0);
    }
    CHECK(secp521r1_keypair_tweak_add(ctx, &kp, tweak) == 1);
    CHECK(secp521r1_keypair_pub(ctx, &rec_pk, &kp) == 1);
    {
        unsigned char sk_t[66], sk_exp[66];
        memcpy(sk_exp, sk, 66);
        CHECK(secp521r1_ec_seckey_tweak_add(ctx, sk_exp, tweak) == 1);
        CHECK(secp521r1_keypair_sec(ctx, sk_t, &kp) == 1);
        CHECK(memcmp(sk_t, sk_exp, 66) == 0);
    }
    pk_t = pk;
    CHECK(secp521r1_ec_pubkey_tweak_add(ctx, &pk_t, tweak) == 1);
    CHECK(secp521r1_ec_pubkey_cmp(ctx, &rec_pk, &pk_t) == 0);

    /* Scratch space create/destroy lifecycle checks */
    {
        secp521r1_scratch_space *sc = secp521r1_scratch_space_create(ctx, 4096);
        CHECK(sc != NULL);
        secp521r1_scratch_space_destroy(ctx, sc);
        sc = secp521r1_scratch_space_create(ctx, 0);
        CHECK(sc != NULL);
        secp521r1_scratch_space_destroy(ctx, sc);
        secp521r1_scratch_space_destroy(ctx, NULL);
    }

    /* Illegal-argument callback tests (zeroed pubkey, NULL args, zeroed keypair tweak). */
    secp521r1_context_set_illegal_callback(ctx, counting_illegal_cb, &illegal_cnt);
    {
        secp521r1_pubkey zero_pk;
        secp521r1_keypair zero_kp;
        unsigned char out66[66], z66[66];
        size_t outlen = 66;
        int (*volatile parse_fn)(const secp521r1_context *, secp521r1_pubkey *, const unsigned char *, size_t) = secp521r1_ec_pubkey_parse;
        int (*volatile kp_sec_fn)(const secp521r1_context *, unsigned char *, const secp521r1_keypair *) = secp521r1_keypair_sec;
        memset(&zero_pk, 0, sizeof(zero_pk));
        memset(&zero_kp, 0, sizeof(zero_kp));
        memset(out66, 0x55, sizeof(out66));
        memset(z66, 0, sizeof(z66));
        CHECK(secp521r1_ec_pubkey_serialize(ctx, out66, &outlen, &zero_pk, SECP521R1_EC_PACKED) == 0);
        CHECK(illegal_cnt == 1);
        /* Failed typed packed66 serialization must emit unparseable 0x00^66 bytes,
         * while valid x = 0 uses 0x08 || 0x00^65. */
        {
            unsigned char x0_66[66];
            secp521r1_pubkey parsed_bad, pk_x0;
            secp521r1_silentpayments_label zero_lbl;
            secp521r1_pubkey out_sp;
            secp521r1_pubkey *outs_sp[1];
            unsigned char outpt[36];
            memset(x0_66, 0, sizeof(x0_66));
            x0_66[0] = 0x08U;
            memset(&zero_lbl, 0, sizeof(zero_lbl));
            memset(outpt, 0x12, sizeof(outpt));
            CHECK(memcmp(out66, z66, 66) == 0);
            CHECK(secp521r1_ec_pubkey_parse(ctx, &parsed_bad, z66, 66) == 0);
            CHECK(secp521r1_ec_pubkey_parse(ctx, &pk_x0, x0_66, 66) == 1);
            CHECK(secp521r1_ec_pubkey_cmp(ctx, &zero_pk, &pk_x0) != 0);
            CHECK(secp521r1_ec_pubkey_cmp(ctx, &pk_x0, &zero_pk) != 0);
            illegal_cnt = 1;
            memset(out66, 0x55, sizeof(out66));
            CHECK(secp521r1_silentpayments_recipient_label_serialize(ctx, out66, &zero_lbl) == 0);
            CHECK(memcmp(out66, z66, 66) == 0);
            CHECK(secp521r1_ec_pubkey_parse(ctx, &parsed_bad, out66, 66) == 0);
            /* sender_create_outputs zeroes non-NULL outputs on early illegal-arg returns. */
            {
                int (*volatile sp_send_fn)(
                    const secp521r1_context *,
                    secp521r1_pubkey **,
                    const secp521r1_silentpayments_recipient **,
                    size_t,
                    const unsigned char *,
                    const secp521r1_keypair * const *,
                    size_t,
                    const unsigned char * const *,
                    size_t
                ) = secp521r1_silentpayments_sender_create_outputs;
                memset(&out_sp, 0x77, sizeof(out_sp));
                outs_sp[0] = &out_sp;
                CHECK(sp_send_fn(ctx, outs_sp, NULL, 1, outpt, NULL, 0, NULL, 0) == 0);
                CHECK(memcmp(&out_sp, &zero_pk, sizeof(out_sp)) == 0);
            }
            illegal_cnt = 1;
        }
        CHECK(parse_fn(ctx, &pk_t, NULL, 66) == 0);
        CHECK(illegal_cnt == 2);
        CHECK(secp521r1_ecdsa_recoverable_signature_parse_compact(ctx, &rsig2, compact, 4) == 0);
        CHECK(illegal_cnt == 3);
        CHECK(kp_sec_fn(ctx, out66, NULL) == 0);
        CHECK(illegal_cnt == 4);
        CHECK(memcmp(out66, z66, 66) == 0);
        CHECK(secp521r1_keypair_tweak_add(ctx, &zero_kp, tweak) == 0);
        CHECK(illegal_cnt == 5);
    }
    secp521r1_context_set_illegal_callback(ctx, NULL, NULL);
    printf("  Recovery, Extrakeys, and illegal-argument callback checks PASSED.\n");
}

/* 7. Comprehensive negative and boundary API checks. */
static void test_negative_and_boundary_apis(secp521r1_context *ctx) {
    unsigned char bad_keys[5][66];
    unsigned char sk[66], neg_sk[66], zero66[66], msg64[64], out64[64], ser133[133], ser66[66];
    secp521r1_pubkey pk, pk_neg, pk_out;
    secp521r1_ecdsa_signature sig;
    secp521r1_keypair kp;
    size_t i, outlen;

    /* Exact n = 0x01ffffffffffffffff...a51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409 */
    memset(bad_keys[0], 0, 66); /* 0 */
    hex_to_bytes(bad_keys[1],
        "01ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"
        "fffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409", 66); /* exact n */
    memcpy(bad_keys[2], bad_keys[1], 66);
    bad_keys[2][65] += 1; /* n + 1 */
    memset(bad_keys[3], 0, 66); bad_keys[3][0] = 0x02; /* 2^521 */
    memset(bad_keys[4], 0xff, 66); /* 2^528 - 1 */

    memset(msg64, 0x22, sizeof(msg64));
    memset(zero66, 0, sizeof(zero66));
    set_small_be66(sk, 0x12345U);
    CHECK(secp521r1_ec_pubkey_create(ctx, &pk, sk) == 1);

    for (i = 0; i < 5; i++) {
        unsigned char kcopy[66];
        memcpy(kcopy, bad_keys[i], 66);
        CHECK(secp521r1_ec_seckey_verify(ctx, bad_keys[i]) == 0);
        CHECK(secp521r1_ec_pubkey_create(ctx, &pk_out, bad_keys[i]) == 0);
        CHECK(secp521r1_ec_seckey_negate(ctx, kcopy) == 0);
        CHECK(secp521r1_ecdsa_sign(ctx, &sig, msg64, bad_keys[i], NULL, NULL) == 0);
        CHECK(secp521r1_ecdh(ctx, out64, &pk, bad_keys[i], NULL, NULL) == 0);
        CHECK(secp521r1_keypair_create(ctx, &kp, bad_keys[i]) == 0);
    }

    /* Tweak boundary checks: tweak == 0 (add no-op / mul fails), tweak >= n (fails), tweak == -sk (add fails) */
    memcpy(neg_sk, sk, 66);
    CHECK(secp521r1_ec_seckey_negate(ctx, neg_sk) == 1);
    {
        unsigned char ktmp[66];
        secp521r1_pubkey ptmp = pk;
        memcpy(ktmp, sk, 66);
        CHECK(secp521r1_ec_seckey_tweak_add(ctx, ktmp, zero66) == 1 && memcmp(ktmp, sk, 66) == 0);
        CHECK(secp521r1_ec_pubkey_tweak_add(ctx, &ptmp, zero66) == 1 && secp521r1_ec_pubkey_cmp(ctx, &ptmp, &pk) == 0);
        CHECK(secp521r1_ec_seckey_tweak_mul(ctx, ktmp, zero66) == 0);
        CHECK(secp521r1_ec_pubkey_tweak_mul(ctx, &ptmp, zero66) == 0);

        memcpy(ktmp, sk, 66);
        ptmp = pk;
        CHECK(secp521r1_ec_seckey_tweak_add(ctx, ktmp, bad_keys[1]) == 0);
        CHECK(secp521r1_ec_pubkey_tweak_add(ctx, &ptmp, bad_keys[1]) == 0);

        memcpy(ktmp, sk, 66);
        ptmp = pk;
        CHECK(secp521r1_ec_seckey_tweak_add(ctx, ktmp, neg_sk) == 0);
        CHECK(secp521r1_ec_pubkey_tweak_add(ctx, &ptmp, neg_sk) == 0);
    }

    /* ec_pubkey_combine(P, -P) == O must fail; ec_pubkey_sort(n=0/1) must succeed. */
    pk_neg = pk;
    CHECK(secp521r1_ec_pubkey_negate(ctx, &pk_neg) == 1);
    {
        const secp521r1_pubkey *pair[2];
        pair[0] = &pk; pair[1] = &pk_neg;
        CHECK(secp521r1_ec_pubkey_combine(ctx, &pk_out, pair, 2) == 0);
        CHECK(secp521r1_ec_pubkey_sort(ctx, pair, 0) == 1);
        CHECK(secp521r1_ec_pubkey_sort(ctx, pair, 1) == 1);
        CHECK(secp521r1_ec_pubkey_sort(ctx, pair, 2) == 1);
        CHECK(secp521r1_ec_pubkey_cmp(ctx, pair[0], pair[1]) <= 0);
    }

    /* Malformed typed packed66 / SEC1 / hybrid encodings and undersized buffers */
    outlen = 66;
    CHECK(secp521r1_ec_pubkey_serialize(ctx, ser66, &outlen, &pk, SECP521R1_EC_PACKED) == 1);
    CHECK((ser66[0] & 0xfcU) == 0x08U);
    /* Any header bits outside 000010xx MUST be rejected! */
    for (i = 2; i <= 7; i++) {
        unsigned char bad66[66];
        memcpy(bad66, ser66, 66);
        bad66[0] ^= (unsigned char)(1U << i);
        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk_out, bad66, 66) == 0);
    }
    /* Hybrid SEC1 with wrong parity byte MUST be rejected, correct parity accepted */
    outlen = 133;
    CHECK(secp521r1_ec_pubkey_serialize(ctx, ser133, &outlen, &pk, SECP521R1_EC_UNCOMPRESSED) == 1);
    {
        int y_odd = ser133[132] & 1;
        ser133[0] = (unsigned char)(y_odd ? 0x07 : 0x06);
        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk_out, ser133, 133) == 1);
        ser133[0] = (unsigned char)(y_odd ? 0x06 : 0x07);
        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk_out, ser133, 133) == 0);
        ser133[0] = 0x05;
        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk_out, ser133, 133) == 0);
        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk_out, ser133, 65) == 0);
        CHECK(secp521r1_ec_pubkey_parse(ctx, &pk_out, ser133, 68) == 0);
    }
    /* Undersized DER serialize buffer returns 0 */
    CHECK(secp521r1_ecdsa_sign(ctx, &sig, msg64, sk, NULL, NULL) == 1);
    {
        unsigned char der_small[10];
        size_t derlen = sizeof(der_small);
        CHECK(secp521r1_ecdsa_signature_serialize_der(ctx, der_small, &derlen, &sig) == 0);
        /* Query-only ecdsa_signature_normalize(sigout == NULL) */
        CHECK(secp521r1_ecdsa_signature_normalize(ctx, NULL, &sig) == 0);
    }

    /* tagged_shake256 with NULL/zero-length optional buffers */
    {
        unsigned char out16[16];
        CHECK(secp521r1_tagged_shake256(ctx, NULL, 0, NULL, 0, NULL, 0) == 1);
        CHECK(secp521r1_tagged_shake256(ctx, out16, 16, NULL, 0, NULL, 0) == 1);
        CHECK(secp521r1_tagged_shake256(ctx, out16, 16, (const unsigned char *)"t", 1, NULL, 0) == 1);
    }

    /* Deterministic MuSig2 & Adaptor negative-path checks */
    {
        unsigned char sk1[66], sk2[66], r1[32], r2[32], zpresig[131], out_sig[131];
        unsigned char bad_tweak[66], neg_z[66], ps_ser[66];
        secp521r1_keypair kp1, kp2;
        secp521r1_pubkey pk1, pk2, agg_pk, tweaked_pk;
        const secp521r1_pubkey *pks[2];
        secp521r1_musig_keyagg_cache cache, cache_bad;
        secp521r1_musig_secnonce sn1, sn2;
        secp521r1_musig_pubnonce pn1, pn2;
        const secp521r1_musig_pubnonce *pns[2];
        secp521r1_musig_aggnonce aggn;
        secp521r1_musig_session sess, sess_other;
        secp521r1_musig_partial_sig psig1, psig2, psig_bad;
        const unsigned char m1[4] = { 'm', 's', 'g', '1' };
        const unsigned char m2[4] = { 'm', 's', 'g', '2' };

        set_small_be66(sk1, 0x101U);
        set_small_be66(sk2, 0x202U);
        CHECK(secp521r1_keypair_create(ctx, &kp1, sk1) == 1);
        CHECK(secp521r1_keypair_create(ctx, &kp2, sk2) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &pk1, &kp1) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &pk2, &kp2) == 1);
        pks[0] = &pk1; pks[1] = &pk2;
        CHECK(secp521r1_musig_pubkey_agg(ctx, &agg_pk, &cache, pks, 2) == 1);

        /* Overflow tweak (>= n) MUST fail without corrupting valid cache copies. */
        cache_bad = cache;
        memcpy(bad_tweak, bad_keys[1], 66);
        CHECK(secp521r1_musig_pubkey_ec_tweak_add(ctx, &tweaked_pk, &cache_bad, bad_tweak) == 0);

        /* Generate two valid sessions on different messages and verify cross-session rejection. */
        memset(r1, 0x11, 32); memset(r2, 0x22, 32);
        CHECK(secp521r1_musig_nonce_gen(ctx, &sn1, &pn1, r1, sk1, &pk1, m1, sizeof(m1), &cache) == 1);
        CHECK(secp521r1_musig_nonce_gen(ctx, &sn2, &pn2, r2, sk2, &pk2, m1, sizeof(m1), &cache) == 1);
        pns[0] = &pn1; pns[1] = &pn2;
        CHECK(secp521r1_musig_nonce_agg(ctx, &aggn, pns, 2) == 1);
        CHECK(secp521r1_musig_nonce_process(ctx, &sess, &aggn, m1, sizeof(m1), &cache, NULL) == 1);
        CHECK(secp521r1_musig_nonce_process(ctx, &sess_other, &aggn, m2, sizeof(m2), &cache, NULL) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &psig1, &sn1, &kp1, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sign(ctx, &psig2, &sn2, &kp2, &cache, &sess) == 1);
        CHECK(secp521r1_musig_partial_sig_verify(ctx, &psig1, &pn1, &pk1, &cache, &sess) == 1);
        /* Wrong pubnonce, wrong signer pk, wrong session, and tampered partial sig MUST fail! */
        CHECK(secp521r1_musig_partial_sig_verify(ctx, &psig1, &pn2, &pk1, &cache, &sess) == 0);
        CHECK(secp521r1_musig_partial_sig_verify(ctx, &psig1, &pn1, &pk2, &cache, &sess) == 0);
        CHECK(secp521r1_musig_partial_sig_verify(ctx, &psig1, &pn1, &pk1, &cache, &sess_other) == 0);
        CHECK(secp521r1_musig_partial_sig_serialize(ctx, ps_ser, &psig1) == 1);
        ps_ser[65] ^= 0x01;
        CHECK(secp521r1_musig_partial_sig_parse(ctx, &psig_bad, ps_ser) == 1);
        CHECK(secp521r1_musig_partial_sig_verify(ctx, &psig_bad, &pn1, &pk1, &cache, &sess) == 0);

        /* Bound & preprocessed MuSig2 nonce context enforcement (M-02):
         * - Bound nonce for m1 MUST fail on m2 session and on tweaked roster session
         * - Preprocessed nonce for cache MUST fail on tweaked roster, succeed on m2
         * - Early nonce MUST fail on mismatched (cache, sess_tw) and succeed on matching (cache_tw, sess_tw)
         * - Empty-message bound nonce ("", 0) MUST succeed on nonce_process(NULL, 0) session
         * - Mutated second_pk or tweak in keyagg_cache (with same pks_hash & pk) MUST fail
         * - Tampered bound_mode (downgrade 2 -> 0 or invalid mode 9) MUST fail MAC check + scrub
         * - msg == NULL with msglen > 0 MUST trigger illegal_callback in nonce_gen / nonce_gen_counter */
        {
            unsigned char tw66[66], sk3[66], zsn[sizeof(secp521r1_musig_secnonce)];
            secp521r1_pubkey pk3, agg_other;
            const secp521r1_pubkey *pks_other[2];
            secp521r1_musig_keyagg_cache cache_tw = cache, cache_mut, cache_other;
            secp521r1_musig_session sess_tw, sess_empty;
            secp521r1_musig_secnonce sn_b, sn_pre_bad, sn_pre_ok, sn_early_bad, sn_early_ok;
            secp521r1_musig_pubnonce pn_tmp;
            secp521r1_musig_partial_sig ps_tmp;
            const unsigned char empty_msg[1] = { 0 };
            int musig_illegal_cnt = 0;

            memset(zsn, 0, sizeof(zsn));
            set_small_be66(tw66, 0x77U);
            set_small_be66(sk3, 0x33U);
            CHECK(secp521r1_ec_pubkey_create(ctx, &pk3, sk3) == 1);
            pks_other[0] = &pk3; pks_other[1] = &pk2;
            CHECK(secp521r1_musig_pubkey_agg(ctx, &agg_other, &cache_other, pks_other, 2) == 1);
            CHECK(secp521r1_musig_pubkey_ec_tweak_add(ctx, &tweaked_pk, &cache_tw, tw66) == 1);
            CHECK(secp521r1_musig_nonce_process(ctx, &sess_tw, &aggn, m1, sizeof(m1), &cache_tw, NULL) == 1);
            CHECK(secp521r1_musig_nonce_process(ctx, &sess_empty, &aggn, NULL, 0, &cache, NULL) == 1);

            /* partial_sig_verify MUST reject keyagg_cache mismatched with session
             * (tweaked same roster or unrelated roster sharing the same second key). */
            CHECK(secp521r1_musig_partial_sig_verify(ctx, &psig1, &pn1, &pk1, &cache_tw, &sess) == 0);
            CHECK(secp521r1_musig_partial_sig_verify(ctx, &psig2, &pn2, &pk2, &cache_tw, &sess) == 0);
            CHECK(secp521r1_musig_partial_sig_verify(ctx, &psig2, &pn2, &pk2, &cache_other, &sess) == 0);

            /* Bound nonce for (cache, m1) rejected on (cache, m2), and secnonce is scrubbed. */
            memset(r1, 0x33, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_b, &pn_tmp, r1, sk1, &pk1, m1, sizeof(m1), &cache) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_b, &kp1, &cache, &sess_other) == 0);
            CHECK(memcmp(&sn_b, zsn, sizeof(zsn)) == 0);

            /* Bound nonce for (cache, m1) rejected on tweaked (cache_tw, m1). */
            memset(r1, 0x34, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_b, &pn_tmp, r1, sk1, &pk1, m1, sizeof(m1), &cache) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_b, &kp1, &cache_tw, &sess_tw) == 0);
            CHECK(memcmp(&sn_b, zsn, sizeof(zsn)) == 0);

            /* Preprocessed nonce for cache rejected on tweaked cache_tw, accepted on (cache, m2). */
            memset(r1, 0x35, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_pre_bad, &pn_tmp, r1, sk1, &pk1, NULL, 0, &cache) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_pre_bad, &kp1, &cache_tw, &sess_tw) == 0);
            memset(r1, 0x36, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_pre_ok, &pn_tmp, r1, sk1, &pk1, NULL, 0, &cache) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_pre_ok, &kp1, &cache, &sess_other) == 1);

            /* Early nonce rejected when keyagg_cache doesn't match session, accepted when matching. */
            memset(r1, 0x37, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_early_bad, &pn_tmp, r1, sk1, &pk1, NULL, 0, NULL) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_early_bad, &kp1, &cache, &sess_tw) == 0);
            memset(r1, 0x38, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_early_ok, &pn_tmp, r1, sk1, &pk1, NULL, 0, NULL) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_early_ok, &kp1, &cache_tw, &sess_tw) == 1);

            /* Empty-message bound nonce (non-NULL ptr, msglen == 0) matches nonce_process(NULL, 0)
             * and is rejected on non-empty message session. */
            memset(r1, 0x39, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_b, &pn_tmp, r1, sk1, &pk1, empty_msg, 0, &cache) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_b, &kp1, &cache, &sess_empty) == 1);
            memset(r1, 0x3a, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_b, &pn_tmp, r1, sk1, &pk1, empty_msg, 0, &cache) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_b, &kp1, &cache, &sess) == 0);
            CHECK(memcmp(&sn_b, zsn, sizeof(zsn)) == 0);

            /* Full keyagg_cache binding: mutating only second_pk (offset 136) or tweak (offset 332)
             * while leaving pk and pks_hash identical MUST be rejected. */
            cache_mut = cache;
            memcpy(&cache_mut.data[136], &cache.data[4], 132); /* valid curve point != pk2 */
            memset(r1, 0x3b, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_b, &pn_tmp, r1, sk1, &pk1, m1, sizeof(m1), &cache) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_b, &kp1, &cache_mut, &sess) == 0);
            CHECK(memcmp(&sn_b, zsn, sizeof(zsn)) == 0);

            cache_mut = cache;
            memcpy(&cache_mut.data[332], tw66, 66); /* valid non-zero tweak < n */
            memset(r1, 0x3c, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_b, &pn_tmp, r1, sk1, &pk1, m1, sizeof(m1), &cache) == 1);
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_b, &kp1, &cache_mut, &sess) == 0);
            CHECK(memcmp(&sn_b, zsn, sizeof(zsn)) == 0);

            /* Tampered bound_mode (downgrade 2 -> 0 or out-of-range mode 9) and invalid
             * (NULL, msglen > 0) arguments MUST trigger illegal_callback and fail closed. */
            secp521r1_context_set_illegal_callback(ctx, counting_illegal_cb, &musig_illegal_cnt);

            memset(r1, 0x3d, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_b, &pn_tmp, r1, sk1, &pk1, m1, sizeof(m1), &cache) == 1);
            sn_b.data[268] = 0; /* attempt downgrade from BOUND_MESSAGE to BOUND_EARLY */
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_b, &kp1, &cache, &sess_other) == 0);
            CHECK(musig_illegal_cnt == 1);
            CHECK(memcmp(&sn_b, zsn, sizeof(zsn)) == 0);

            memset(r1, 0x3e, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_b, &pn_tmp, r1, sk1, &pk1, m1, sizeof(m1), &cache) == 1);
            sn_b.data[268] = 9; /* out-of-range mode byte (triggers MAC rejection before range check) */
            CHECK(secp521r1_musig_partial_sign(ctx, &ps_tmp, &sn_b, &kp1, &cache, &sess) == 0);
            CHECK(musig_illegal_cnt == 2);
            CHECK(memcmp(&sn_b, zsn, sizeof(zsn)) == 0);

            memset(r1, 0x3f, 32);
            CHECK(secp521r1_musig_nonce_gen(ctx, &sn_b, &pn_tmp, r1, sk1, &pk1, NULL, 1, &cache) == 0);
            CHECK(musig_illegal_cnt == 3);
            CHECK(secp521r1_musig_nonce_gen_counter(ctx, &sn_b, &pn_tmp, 1, &kp1, NULL, 1, &cache, NULL) == 0);
            CHECK(musig_illegal_cnt == 4);

            secp521r1_context_set_illegal_callback(ctx, NULL, NULL);
        }

        /* Adaptor adapt: s = z + t == 0 (mod n) is valid in Schnorr (0 <= s < n),
         * while overflowing z >= n or invalid adaptor secret MUST fail and zero out_sig! */
        memset(zpresig, 0, sizeof(zpresig));
        zpresig[0] = (unsigned char)(0x18U | ((sk1[0] & 0x01U) << 2)); /* valid R = (0, even y), s[520] */
        memcpy(zpresig + 66, sk1 + 1, 65);
        memcpy(neg_z, sk1, 66);
        CHECK(secp521r1_ec_seckey_negate(ctx, neg_z) == 1);
        memset(out_sig, 0x77, sizeof(out_sig));
        CHECK(secp521r1_adaptor_adapt(ctx, out_sig, zpresig, neg_z) == 1);
        {
            unsigned char z131[131];
            memset(z131, 0, sizeof(z131));
            CHECK((out_sig[0] & 0x04U) == 0);
            CHECK(memcmp(out_sig + 66, z131, 65) == 0);
            /* Overflow z >= n must fail and zero out_sig */
            zpresig[0] = (unsigned char)(0x18U | ((bad_keys[1][0] & 0x01U) << 2));
            memcpy(zpresig + 66, bad_keys[1] + 1, 65);
            memset(out_sig, 0x77, sizeof(out_sig));
            CHECK(secp521r1_adaptor_adapt(ctx, out_sig, zpresig, sk2) == 0);
            CHECK(memcmp(out_sig, z131, 131) == 0);
            /* Invalid adaptor secret (0) must fail and zero out_sig */
            zpresig[0] = (unsigned char)(0x18U | ((sk1[0] & 0x01U) << 2));
            memcpy(zpresig + 66, sk1 + 1, 65);
            memset(out_sig, 0x77, sizeof(out_sig));
            CHECK(secp521r1_adaptor_adapt(ctx, out_sig, zpresig, bad_keys[0]) == 0);
            CHECK(memcmp(out_sig, z131, 131) == 0);
        }
        /* Variable-base 128-bit scalar + projective blinding invariance checks:
         * ECDH, EllSq XDH, and pubkey_tweak_mul MUST produce bit-for-bit identical
         * results on unblinded (seed=NULL) vs multiple distinct random seeds,
         * across boundary odd/even scalars (1, 2, n-2, n-1, and sk). */
        {
            secp521r1_context *ctx_plain = secp521r1_context_create(SECP521R1_CONTEXT_NONE);
            unsigned char edge_scalars[5][66];
            unsigned char sd[32], ref_sh[32], cur_sh[32], ell_a[132], ell_b[132], aux32[32];
            unsigned char ref_xdh[32], cur_xdh[32];
            size_t si, seed_i;

            CHECK(ctx_plain != NULL);
            set_small_be66(edge_scalars[0], 1U);
            set_small_be66(edge_scalars[1], 2U);
            memcpy(edge_scalars[2], bad_keys[1], 66); /* n */
            edge_scalars[2][65] -= 1; /* n - 1 (even) */
            memcpy(edge_scalars[3], bad_keys[1], 66);
            edge_scalars[3][65] -= 2; /* n - 2 (odd) */
            memcpy(edge_scalars[4], sk, 66);

            memset(aux32, 0x55, sizeof(aux32));
            CHECK(secp521r1_ellsq_create(ctx_plain, ell_a, sk1, aux32) == 1);
            CHECK(secp521r1_ellsq_create(ctx_plain, ell_b, sk2, aux32) == 1);

            for (si = 0; si < 5; si++) {
                secp521r1_pubkey ref_tw = pk, cur_tw;
                CHECK(secp521r1_ecdh(ctx_plain, ref_sh, &pk, edge_scalars[si], NULL, NULL) == 1);
                CHECK(secp521r1_ellsq_xdh(ctx_plain, ref_xdh, ell_a, ell_b, edge_scalars[si], 0, NULL, NULL) == 1);
                CHECK(secp521r1_ec_pubkey_tweak_mul(ctx_plain, &ref_tw, edge_scalars[si]) == 1);

                for (seed_i = 0; seed_i < 3; seed_i++) {
                    memset(sd, (int)(0x11 + seed_i * 0x41), sizeof(sd));
                    CHECK(secp521r1_context_randomize(ctx, sd) == 1);
                    CHECK(secp521r1_ecdh(ctx, cur_sh, &pk, edge_scalars[si], NULL, NULL) == 1);
                    CHECK(memcmp(ref_sh, cur_sh, 32) == 0);
                    CHECK(secp521r1_ellsq_xdh(ctx, cur_xdh, ell_a, ell_b, edge_scalars[si], 0, NULL, NULL) == 1);
                    CHECK(memcmp(ref_xdh, cur_xdh, 32) == 0);
                    cur_tw = pk;
                    CHECK(secp521r1_ec_pubkey_tweak_mul(ctx, &cur_tw, edge_scalars[si]) == 1);
                    CHECK(secp521r1_ec_pubkey_cmp(ctx, &ref_tw, &cur_tw) == 0);
                }
            }
            /* Re-randomizing with NULL clears blinding and still matches. */
            CHECK(secp521r1_context_randomize(ctx, NULL) == 1);
            CHECK(secp521r1_ecdh(ctx, cur_sh, &pk, edge_scalars[4], NULL, NULL) == 1);
            CHECK(secp521r1_ecdh(ctx_plain, ref_sh, &pk, edge_scalars[4], NULL, NULL) == 1);
            CHECK(memcmp(ref_sh, cur_sh, 32) == 0);
            memset(sd, 0x37, sizeof(sd));
            CHECK(secp521r1_context_randomize(ctx, sd) == 1);
            /* keypair_tweak_add on secp521r1_context_static must match full context. */
            {
                secp521r1_keypair kp_full, kp_static;
                unsigned char tw_ok[66];
                set_small_be66(tw_ok, 0x556677U);
                CHECK(secp521r1_keypair_create(ctx, &kp_full, edge_scalars[0]) == 1);
                kp_static = kp_full;
                CHECK(secp521r1_keypair_tweak_add(ctx, &kp_full, tw_ok) == 1);
                CHECK(secp521r1_keypair_tweak_add(secp521r1_context_static, &kp_static, tw_ok) == 1);
                CHECK(memcmp(&kp_full, &kp_static, sizeof(kp_full)) == 0);
            }
            /* adaptor_adapt and adaptor_extract must reject malformed packed R. */
            {
                unsigned char bad_presig[131], bad_sig[131], out_t[66], sk_a[66];
                memset(bad_presig, 0xff, 66);
                bad_presig[0] = 0x19U; /* valid header with x = p (field overflow) */
                memset(bad_presig + 66, 0, 65);
                bad_presig[130] = 1;
                memcpy(bad_sig, bad_presig, 66);
                memset(bad_sig + 66, 0, 65);
                bad_sig[130] = 2;
                set_small_be66(sk_a, 3);
                CHECK(secp521r1_adaptor_adapt(ctx, bad_sig, bad_presig, sk_a) == 0);
                /* Restore matching malformed R (adapt zeroes bad_sig on failure)
                 * so adaptor_extract reaches the packed-R parse check. */
                memcpy(bad_sig, bad_presig, 66);
                memset(bad_sig + 66, 0, 65);
                bad_sig[130] = 2;
                CHECK(secp521r1_adaptor_extract(ctx, out_t, bad_sig, bad_presig, NULL) == 0);
                /* Also reject invalid sig header byte (0x08 instead of 0x18). */
                bad_presig[0] = 0x08U;
                memset(bad_presig + 1, 0, 65);
                memcpy(bad_sig, bad_presig, 131);
                CHECK(secp521r1_adaptor_adapt(ctx, bad_sig, bad_presig, sk_a) == 0);
                memcpy(bad_sig, bad_presig, 131);
                CHECK(secp521r1_adaptor_extract(ctx, out_t, bad_sig, bad_presig, NULL) == 0);
            }
            secp521r1_context_destroy(ctx_plain);
        }
    }

    printf("  Negative and boundary API checks PASSED.\n");
}

/* 3c. bip-schnorr-secp521r1 BatchVerify tests (n=0,1,2,3,16,64, mixed/empty msgs, duplicates,
 *     single-entry corruptions, multi-chunk & NULL scratch fallback, static ctx, illegal args). */
static void test_schnorr_batch_verify(const secp521r1_context *ctx) {
    static unsigned char sigs[64][131], msgs[64][48];
    static secp521r1_pubkey pks[64];
    const unsigned char *sig_ptrs[64], *msg_ptrs[64], *tmp_sigs[64], *tmp_msgs[64];
    size_t msg_lens[64], tmp_lens[64];
    const secp521r1_pubkey *pk_ptrs[64], *tmp_pks[64];
    secp521r1_scratch_space *sc_big, *sc_small, *sc_tiny;
    static const size_t sizes[6] = { 0, 1, 2, 3, 16, 64 };
    unsigned char bad[131], bad2[131], n_bytes[66];
    const unsigned char empty_dummy[1] = { 0 };
    size_t i, si;
    int illegal_cnt = 0;

    hex_to_bytes(n_bytes,
        "01ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"
        "fffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409", 66);

    sc_big = secp521r1_scratch_space_create(ctx, 512U * 1024U);
    sc_small = secp521r1_scratch_space_create(ctx, 16U * 1024U);
    sc_tiny = secp521r1_scratch_space_create(ctx, 512U);
    CHECK(sc_big != NULL && sc_small != NULL && sc_tiny != NULL);

    for (i = 0; i < 64; i++) {
        unsigned char sk[66], aux[32];
        secp521r1_keypair kp;
        size_t j;
        /* Include duplicates at index 10 == index 1 and mixed message lengths incl. 0. */
        if (i == 10) {
            memcpy(sigs[i], sigs[1], 131);
            memcpy(msgs[i], msgs[1], 48);
            pks[i] = pks[1];
            msg_lens[i] = msg_lens[1];
        } else {
            set_small_be66(sk, (unsigned int)(i * 19 + 3));
            CHECK(secp521r1_keypair_create(ctx, &kp, sk) == 1);
            CHECK(secp521r1_keypair_pub(ctx, &pks[i], &kp) == 1);
            for (j = 0; j < 32; j++) aux[j] = (unsigned char)(i ^ (j * 5 + 1));
            for (j = 0; j < 48; j++) msgs[i][j] = (unsigned char)(i * 13 + j * 7);
            if (i == 0 || i == 7) {
                msg_lens[i] = 0;
            } else {
                msg_lens[i] = (i * 11) % 48;
                if (msg_lens[i] == 0) msg_lens[i] = 17;
            }
            if (i == 0) {
                CHECK(secp521r1_schnorrsig_sign(ctx, sigs[i], NULL, 0, &kp, aux) == 1);
            } else if (i == 7) {
                CHECK(secp521r1_schnorrsig_sign(ctx, sigs[i], empty_dummy, 0, &kp, aux) == 1);
            } else {
                CHECK(secp521r1_schnorrsig_sign(ctx, sigs[i], msgs[i], msg_lens[i], &kp, aux) == 1);
            }
        }
        sig_ptrs[i] = sigs[i];
        msg_ptrs[i] = (i == 0) ? NULL : ((i == 7) ? empty_dummy : msgs[i]);
        pk_ptrs[i] = &pks[i];
    }

    /* n = 0 with NULL arrays returns 1. */
    CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, NULL, NULL, NULL, NULL, 0) == 1);
    CHECK(secp521r1_schnorrsig_verify_batch(secp521r1_context_static, NULL, NULL, NULL, NULL, NULL, 0) == 1);

    /* Valid batches across sizes, scratch modes, and static context. */
    for (si = 0; si < 6; si++) {
        size_t n = sizes[si];
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, sig_ptrs, msg_ptrs, msg_lens, pk_ptrs, n) == 1);
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_small, sig_ptrs, msg_ptrs, msg_lens, pk_ptrs, n) == 1);
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_tiny, sig_ptrs, msg_ptrs, msg_lens, pk_ptrs, n) == 1);
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, NULL, sig_ptrs, msg_ptrs, msg_lens, pk_ptrs, n) == 1);
        CHECK(secp521r1_schnorrsig_verify_batch(secp521r1_context_static, sc_big, sig_ptrs, msg_ptrs, msg_lens, pk_ptrs, n) == 1);
    }

    /* Single corrupted entry at start (0), mid (15), and end (63) across failure classes. */
    {
        static const size_t positions[3] = { 0, 15, 63 };
        size_t pi, k;
        for (pi = 0; pi < 3; pi++) {
            size_t pos = positions[pi];
            int mode;
            for (mode = 0; mode < 8; mode++) {
                for (k = 0; k < 64; k++) {
                    tmp_sigs[k] = sig_ptrs[k];
                    tmp_msgs[k] = msg_ptrs[k];
                    tmp_lens[k] = msg_lens[k];
                    tmp_pks[k] = pk_ptrs[k];
                }
                memcpy(bad, sigs[pos], 131);
                if (mode == 0) {
                    bad[130] ^= 0x01U; /* flip s bit */
                    tmp_sigs[pos] = bad;
                } else if (mode == 1) {
                    bad[0] ^= 0x02U; /* flip R y-parity bit */
                    tmp_sigs[pos] = bad;
                } else if (mode == 2) {
                    bad[65] ^= 0x01U; /* flip x(R) */
                    tmp_sigs[pos] = bad;
                } else if (mode == 3) {
                    /* off-curve R: x = 3 */
                    bad[0] = 0x18U;
                    memset(bad + 1, 0, 64);
                    bad[65] = 0x03U;
                    tmp_sigs[pos] = bad;
                } else if (mode == 4) {
                    /* s == n */
                    bad[0] = (unsigned char)((bad[0] & 0xfbU) | ((n_bytes[0] & 1U) << 2));
                    memcpy(bad + 66, n_bytes + 1, 65);
                    tmp_sigs[pos] = bad;
                } else if (mode == 5) {
                    /* bad header byte */
                    bad[0] = 0x08U;
                    tmp_sigs[pos] = bad;
                } else if (mode == 6) {
                    /* swapped message */
                    size_t other = (pos + 1) % 64;
                    tmp_msgs[pos] = msg_ptrs[other];
                    tmp_lens[pos] = msg_lens[other];
                } else {
                    /* wrong pubkey */
                    tmp_pks[pos] = pk_ptrs[(pos + 1) % 64];
                }
                CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, tmp_sigs, tmp_msgs, tmp_lens, tmp_pks, 64) == 0);
                CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_small, tmp_sigs, tmp_msgs, tmp_lens, tmp_pks, 64) == 0);
                CHECK(secp521r1_schnorrsig_verify_batch(ctx, NULL, tmp_sigs, tmp_msgs, tmp_lens, tmp_pks, 64) == 0);
            }
        }
    }
    /* Single invalid signature (n = 1). */
    memcpy(bad, sigs[0], 131);
    bad[130] ^= 0x01U;
    tmp_sigs[0] = bad;
    CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, tmp_sigs, msg_ptrs, msg_lens, pk_ptrs, 1) == 0);

    /* Randomizer cancellation tests: s_a += delta, s_b -= delta (mod n) MUST be rejected!
     * Covers a_0=1 vs a_1 (0,1), two lanes in ChaCha block 0 (1,2), diff blocks (1,5), and diff chunks (1,20). */
    {
        static const size_t pairs[4][2] = { { 0, 1 }, { 1, 2 }, { 1, 5 }, { 1, 20 } };
        size_t pi, k;
        unsigned char delta[66], neg_delta[66], sa[66], sb[66];
        set_small_be66(delta, 0x1234567U);
        memcpy(neg_delta, delta, 66);
        CHECK(secp521r1_ec_seckey_negate(ctx, neg_delta) == 1);
        for (pi = 0; pi < 4; pi++) {
            size_t a = pairs[pi][0];
            size_t b = pairs[pi][1];
            for (k = 0; k < 64; k++) {
                tmp_sigs[k] = sig_ptrs[k];
            }
            memcpy(bad, sigs[a], 131);
            memcpy(bad2, sigs[b], 131);
            sa[0] = (unsigned char)((bad[0] >> 2) & 0x01U);
            memcpy(sa + 1, bad + 66, 65);
            sb[0] = (unsigned char)((bad2[0] >> 2) & 0x01U);
            memcpy(sb + 1, bad2 + 66, 65);
            CHECK(secp521r1_ec_seckey_tweak_add(ctx, sa, delta) == 1);
            CHECK(secp521r1_ec_seckey_tweak_add(ctx, sb, neg_delta) == 1);
            bad[0] = (unsigned char)((bad[0] & 0xfbU) | ((sa[0] & 0x01U) << 2));
            memcpy(bad + 66, sa + 1, 65);
            bad2[0] = (unsigned char)((bad2[0] & 0xfbU) | ((sb[0] & 0x01U) << 2));
            memcpy(bad2 + 66, sb + 1, 65);
            tmp_sigs[a] = bad;
            tmp_sigs[b] = bad2;
            CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, tmp_sigs, msg_ptrs, msg_lens, pk_ptrs, 64) == 0);
            CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_small, tmp_sigs, msg_ptrs, msg_lens, pk_ptrs, 64) == 0);
            CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_tiny, tmp_sigs, msg_ptrs, msg_lens, pk_ptrs, 64) == 0);
        }
    }

    /* Illegal-argument callback checks (strict C89 constant initializers). */
    {
        secp521r1_context *tmp_ctx = secp521r1_context_clone(ctx);
        const unsigned char *null_msg[2];
        size_t nonzero_len[2];
        const unsigned char *null_sig[2];
        null_msg[0] = NULL; null_msg[1] = msgs[1];
        nonzero_len[0] = 4; nonzero_len[1] = msg_lens[1];
        null_sig[0] = NULL; null_sig[1] = sigs[1];
        CHECK(tmp_ctx != NULL);
        secp521r1_context_set_illegal_callback(tmp_ctx, counting_illegal_cb, &illegal_cnt);
        CHECK(secp521r1_schnorrsig_verify_batch(tmp_ctx, sc_big, NULL, msg_ptrs, msg_lens, pk_ptrs, 2) == 0);
        CHECK(illegal_cnt == 1);
        CHECK(secp521r1_schnorrsig_verify_batch(tmp_ctx, sc_big, null_sig, msg_ptrs, msg_lens, pk_ptrs, 2) == 0);
        CHECK(illegal_cnt == 2);
        CHECK(secp521r1_schnorrsig_verify_batch(tmp_ctx, sc_big, sig_ptrs, null_msg, nonzero_len, pk_ptrs, 2) == 0);
        CHECK(illegal_cnt == 3);
        secp521r1_context_destroy(tmp_ctx);
    }

    /* Same-key batch of 64 (exercises pubkey deduplication merging 64 ae_i into 1 point),
     * duplicate-R_i batch (exercises x-collision fallback to Co-Z Strauss), and n=128. */
    {
        static unsigned char sk_sigs[64][131], sk_msgs[64][32];
        static unsigned char b128_sigs[128][131], b128_msgs[128][32];
        static secp521r1_pubkey b128_pks[128];
        const unsigned char *s_ptrs[128], *m_ptrs[128];
        size_t l_ptrs[128];
        const secp521r1_pubkey *p_ptrs[128];
        unsigned char same_sk[66], bad_sk_sig[131], d[66];
        secp521r1_keypair same_kp;
        secp521r1_pubkey same_pk;
        static const size_t extra_sizes[5] = { 7, 8, 9, 15, 128 };
        size_t k, esi;

        set_small_be66(same_sk, 0x521521U);
        CHECK(secp521r1_keypair_create(ctx, &same_kp, same_sk) == 1);
        CHECK(secp521r1_keypair_pub(ctx, &same_pk, &same_kp) == 1);
        for (k = 0; k < 64; k++) {
            unsigned char aux[32];
            size_t j;
            for (j = 0; j < 32; j++) {
                sk_msgs[k][j] = (unsigned char)(k * 29 + j * 3);
                aux[j] = (unsigned char)(k * 7 ^ j);
            }
            CHECK(secp521r1_schnorrsig_sign(ctx, sk_sigs[k], sk_msgs[k], 32, &same_kp, aux) == 1);
            s_ptrs[k] = sk_sigs[k];
            m_ptrs[k] = sk_msgs[k];
            l_ptrs[k] = 32;
            p_ptrs[k] = &same_pk;
        }
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, s_ptrs, m_ptrs, l_ptrs, p_ptrs, 64) == 1);
        memcpy(bad_sk_sig, sk_sigs[31], 131);
        bad_sk_sig[130] ^= 0x01U;
        s_ptrs[31] = bad_sk_sig;
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, s_ptrs, m_ptrs, l_ptrs, p_ptrs, 64) == 0);
        s_ptrs[31] = sk_sigs[31];

        /* Duplicate R_i (entries 0 and 1 share exact signature/R_i; triggers collision fallback). */
        for (k = 0; k < 64; k++) {
            s_ptrs[k] = sig_ptrs[k];
            m_ptrs[k] = msg_ptrs[k];
            l_ptrs[k] = msg_lens[k];
            p_ptrs[k] = pk_ptrs[k];
        }
        s_ptrs[1] = sig_ptrs[0];
        m_ptrs[1] = msg_ptrs[0];
        l_ptrs[1] = msg_lens[0];
        p_ptrs[1] = pk_ptrs[0];
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, s_ptrs, m_ptrs, l_ptrs, p_ptrs, 64) == 1);
        /* Duplicate R_i with one corrupted signature (in the duplicate pair) must return 0. */
        memcpy(bad_sk_sig, sig_ptrs[0], 131);
        bad_sk_sig[130] ^= 0x01U;
        s_ptrs[1] = bad_sk_sig;
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, s_ptrs, m_ptrs, l_ptrs, p_ptrs, 64) == 0);
        s_ptrs[1] = sig_ptrs[0];

        /* Invalid off-curve R_i at even index (0), odd index (1), and odd tail (8 of n=9). */
        {
            static const size_t bad_pos[3] = { 0, 1, 8 };
            size_t bi;
            for (bi = 0; bi < 3; bi++) {
                size_t bp = bad_pos[bi];
                for (k = 0; k < 9; k++) {
                    s_ptrs[k] = sig_ptrs[k];
                    m_ptrs[k] = msg_ptrs[k];
                    l_ptrs[k] = msg_lens[k];
                    p_ptrs[k] = pk_ptrs[k];
                }
                memcpy(bad_sk_sig, sig_ptrs[bp], 131);
                bad_sk_sig[0] = 0x18U;
                memset(bad_sk_sig + 1, 0, 64);
                bad_sk_sig[65] = 0x03U; /* off-curve x = 3 */
                s_ptrs[bp] = bad_sk_sig;
                CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, s_ptrs, m_ptrs, l_ptrs, p_ptrs, 9) == 0);
            }
        }

        /* Distinct 128-signature batch + boundary sizes 7, 8, 9, 15, 128. */
        for (k = 0; k < 128; k++) {
            secp521r1_keypair kp;
            unsigned char aux[32];
            size_t j;
            set_small_be66(d, (unsigned int)(k * 31 + 17));
            CHECK(secp521r1_keypair_create(ctx, &kp, d) == 1);
            CHECK(secp521r1_keypair_pub(ctx, &b128_pks[k], &kp) == 1);
            for (j = 0; j < 32; j++) {
                b128_msgs[k][j] = (unsigned char)(k * 5 + j * 13);
                aux[j] = (unsigned char)(k + j * 9);
            }
            CHECK(secp521r1_schnorrsig_sign(ctx, b128_sigs[k], b128_msgs[k], 32, &kp, aux) == 1);
            s_ptrs[k] = b128_sigs[k];
            m_ptrs[k] = b128_msgs[k];
            l_ptrs[k] = 32;
            p_ptrs[k] = &b128_pks[k];
        }
        for (esi = 0; esi < 5; esi++) {
            size_t n = extra_sizes[esi];
            CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, s_ptrs, m_ptrs, l_ptrs, p_ptrs, n) == 1);
            CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_small, s_ptrs, m_ptrs, l_ptrs, p_ptrs, n) == 1);
        }
        /* Intermediate scratch sizes exercising pre-check bypass (64 KB, 128 KB) and comb (256 KB). */
        {
            static const size_t mid_sz[3] = { 64U * 1024U, 128U * 1024U, 256U * 1024U };
            size_t mi;
            for (mi = 0; mi < 3; mi++) {
                secp521r1_scratch_space *sc_mid = secp521r1_scratch_space_create(ctx, mid_sz[mi]);
                CHECK(sc_mid != NULL);
                CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_mid, s_ptrs, m_ptrs, l_ptrs, p_ptrs, 64) == 1);
                secp521r1_scratch_space_destroy(ctx, sc_mid);
            }
        }
        memcpy(bad_sk_sig, b128_sigs[127], 131);
        bad_sk_sig[130] ^= 0x01U;
        s_ptrs[127] = bad_sk_sig;
        CHECK(secp521r1_schnorrsig_verify_batch(ctx, sc_big, s_ptrs, m_ptrs, l_ptrs, p_ptrs, 128) == 0);
    }

    secp521r1_scratch_space_destroy(ctx, sc_big);
    secp521r1_scratch_space_destroy(ctx, sc_small);
    secp521r1_scratch_space_destroy(ctx, sc_tiny);
    printf("  bip-schnorr-secp521r1 BatchVerify (n=0..64, chunked, fallback, corruptions, illegal args) PASSED.\n");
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
    test_wycheproof_ecdsa_p1363(ctx);
    test_ecdsa_nonce_retry(ctx);
    test_wycheproof_ecdh(ctx);
    test_schnorr_vectors(ctx);
    test_schnorr_batch_verify(ctx);
    test_protocols(ctx);
    test_silentpayments(ctx);
    test_ellsq(ctx);
    test_recovery_and_callbacks(ctx);
    test_negative_and_boundary_apis(ctx);

    secp521r1_context_destroy(ctx);
    printf("ALL COMPREHENSIVE LIBSECP521R1 VERIFICATION TESTS PASSED.\n");
    return EXIT_SUCCESS;
}

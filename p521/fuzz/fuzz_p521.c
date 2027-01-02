/***********************************************************************
 * Copyright (c) 2026 libsecp521r1 contributors                        *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

/* libFuzzer + standalone ASan/UBSan fuzzing harness for libsecp521r1.
 *
 * Exercises untrusted input decoders and algebraic invariants across:
 *   - packed66 (typed 0x08..0x0B; 0x00^66 invalid, 0x08||0x00^65 valid x=0), SEC1 67B/133B parse/serialize
 *   - Strict ASN.1 DER (including long-form 0x30 0x81 <L>) & compact ECDSA parse/verify
 *   - Recoverable ECDSA parse/recover/convert
 *   - Schnorr & Adaptor verify/preverify
 *   - HD xpriv/xpub parse/serialize
 *   - MuSig2 pubnonce/aggnonce/partial_sig parse & keyagg duplicate rejection
 *   - Silent Payments label parse & tampered prevouts_summary scan
 *   - ElligatorSquared decode -> on-curve & non-infinity invariant
 */

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "secp521r1.h"
#include "secp521r1_ecdh.h"
#include "secp521r1_recovery.h"
#include "secp521r1_extrakeys.h"
#include "secp521r1_hd.h"
#include "secp521r1_schnorrsig.h"
#include "secp521r1_musig.h"
#include "secp521r1_silentpayments.h"
#include "secp521r1_ellsq.h"

#define FUZZ_CHECK(cond) do { \
    if (!(cond)) { \
        fprintf(stderr, "FUZZ INVARIANT FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
        abort(); \
    } \
} while (0)

static secp521r1_context *fuzz_ctx = NULL;

static void fuzz_noop_cb(const char *msg, void *data) {
    (void)msg; (void)data;
}

static void fuzz_init(void) {
    if (fuzz_ctx == NULL) {
        fuzz_ctx = secp521r1_context_create(SECP521R1_CONTEXT_NONE);
        FUZZ_CHECK(fuzz_ctx != NULL);
        secp521r1_context_set_illegal_callback(fuzz_ctx, fuzz_noop_cb, NULL);
    }
}

int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size);

int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
    uint8_t sel;
    const uint8_t *buf;
    size_t len;

    fuzz_init();
    if (size < 2) return 0;
    sel = data[0] & 7U;
    buf = data + 1;
    len = size - 1;

    switch (sel) {
        case 0: {
            /* Pubkey parse + canonical re-serialize round-trip across packed66/SEC1. */
            secp521r1_pubkey pk, pk2;
            if (secp521r1_ec_pubkey_parse(fuzz_ctx, &pk, buf, len)) {
                unsigned char ser66[66], ser67[67], ser133[133];
                size_t l66 = 66, l67 = 67, l133 = 133;
                FUZZ_CHECK(secp521r1_ec_pubkey_serialize(fuzz_ctx, ser66, &l66, &pk, SECP521R1_EC_PACKED) == 1 && l66 == 66);
                FUZZ_CHECK((ser66[0] & 0xfcU) == 0x08U);
                FUZZ_CHECK(secp521r1_ec_pubkey_parse(fuzz_ctx, &pk2, ser66, 66) == 1);
                FUZZ_CHECK(secp521r1_ec_pubkey_cmp(fuzz_ctx, &pk, &pk2) == 0);
                FUZZ_CHECK(secp521r1_ec_pubkey_serialize(fuzz_ctx, ser67, &l67, &pk, SECP521R1_EC_COMPRESSED) == 1 && l67 == 67);
                FUZZ_CHECK(secp521r1_ec_pubkey_parse(fuzz_ctx, &pk2, ser67, 67) == 1);
                FUZZ_CHECK(secp521r1_ec_pubkey_cmp(fuzz_ctx, &pk, &pk2) == 0);
                FUZZ_CHECK(secp521r1_ec_pubkey_serialize(fuzz_ctx, ser133, &l133, &pk, SECP521R1_EC_UNCOMPRESSED) == 1 && l133 == 133);
                FUZZ_CHECK(secp521r1_ec_pubkey_parse(fuzz_ctx, &pk2, ser133, 133) == 1);
                FUZZ_CHECK(secp521r1_ec_pubkey_cmp(fuzz_ctx, &pk, &pk2) == 0);
                if (len == 66) {
                    /* Packed66 canonical uniqueness */
                    FUZZ_CHECK(memcmp(buf, ser66, 66) == 0);
                }
            }
            break;
        }
        case 1: {
            /* Strict ASN.1 DER ECDSA signature parse -> serialize canonical uniqueness,
             * plus direct ECDSA verify & ECDH on attacker-controlled inputs. */
            secp521r1_ecdsa_signature sig, sig2;
            if (secp521r1_ecdsa_signature_parse_der(fuzz_ctx, &sig, buf, len)) {
                static const unsigned char zero66[66] = { 0 };
                unsigned char der[140], compact[132];
                size_t derlen = sizeof(der);
                int has_zero;
                FUZZ_CHECK(secp521r1_ecdsa_signature_serialize_der(fuzz_ctx, der, &derlen, &sig) == 1);
                FUZZ_CHECK(secp521r1_ecdsa_signature_serialize_compact(fuzz_ctx, compact, &sig) == 1);
                FUZZ_CHECK(secp521r1_ecdsa_signature_parse_compact(fuzz_ctx, &sig2, compact) == 1);
                FUZZ_CHECK(memcmp(&sig, &sig2, sizeof(sig)) == 0);
                FUZZ_CHECK(secp521r1_ecdsa_signature_parse_der(fuzz_ctx, &sig2, der, derlen) == 1);
                FUZZ_CHECK(memcmp(&sig, &sig2, sizeof(sig)) == 0);
                /* Strict DER integers of <=66 bytes with value >= n map to scalar 0,
                 * shortening re-serialized DER by >=65 bytes per overflowing component. */
                has_zero = (memcmp(compact, zero66, 66) == 0) || (memcmp(compact + 66, zero66, 66) == 0);
                if (!has_zero || derlen == len) {
                    FUZZ_CHECK(derlen == len && memcmp(der, buf, len) == 0);
                } else {
                    FUZZ_CHECK(len >= derlen + 65);
                }
            }
            if (len >= 66 + 132 + 64) {
                secp521r1_pubkey pk;
                secp521r1_ecdsa_signature csig;
                if (secp521r1_ec_pubkey_parse(fuzz_ctx, &pk, buf, 66)) {
                    unsigned char ecdh_out[64], sk[66];
                    memset(sk, 0, sizeof(sk));
                    sk[65] = 7;
                    FUZZ_CHECK(secp521r1_ecdh(fuzz_ctx, ecdh_out, &pk, sk, NULL, NULL) == 1);
                    if (secp521r1_ecdsa_signature_parse_compact(fuzz_ctx, &csig, buf + 66)) {
                        int vok = secp521r1_ecdsa_verify(fuzz_ctx, &csig, buf + 198, &pk);
                        FUZZ_CHECK(vok == 0 || vok == 1);
                    }
                }
            }
            break;
        }
        case 2: {
            /* Schnorr verify, Adaptor preverify, and typed seckey / custom-nonce signing. */
            /* Layout: pubkey(66) || adaptor_point(66) || sig(131) || msg(rest). */
            if (len >= 66 + 66 + 131) {
                secp521r1_pubkey pk, adaptor_pk;
                if (secp521r1_ec_pubkey_parse(fuzz_ctx, &pk, buf, 66)) {
                    int s_ok = secp521r1_schnorrsig_verify(fuzz_ctx, buf + 132, buf + 263, len - 263, &pk);
                    FUZZ_CHECK(s_ok == 0 || s_ok == 1);
                    if (secp521r1_ec_pubkey_parse(fuzz_ctx, &adaptor_pk, buf + 66, 66)) {
                        int a_ok = secp521r1_adaptor_preverify(fuzz_ctx, buf + 132, buf + 263, len - 263, &pk, &adaptor_pk);
                        FUZZ_CHECK(a_ok == 0 || a_ok == 1);
                        {
                            /* Exercise BatchVerify (n=2) and check agreement with single verify. */
                            const unsigned char *bsigs[2];
                            const unsigned char *bmsgs[2];
                            size_t blens[2];
                            const secp521r1_pubkey *bpks[2];
                            secp521r1_scratch_space *sc = secp521r1_scratch_space_create(fuzz_ctx, 32768);
                            int b_ok, s2_ok;
                            bsigs[0] = buf + 132; bsigs[1] = buf + 132;
                            bmsgs[0] = buf + 263; bmsgs[1] = buf + 263;
                            blens[0] = len - 263; blens[1] = len - 263;
                            bpks[0] = &pk; bpks[1] = &adaptor_pk;
                            FUZZ_CHECK(sc != NULL);
                            s2_ok = secp521r1_schnorrsig_verify(fuzz_ctx, buf + 132, buf + 263, len - 263, &adaptor_pk);
                            b_ok = secp521r1_schnorrsig_verify_batch(fuzz_ctx, sc, bsigs, bmsgs, blens, bpks, 2);
                            FUZZ_CHECK(b_ok == (s_ok && s2_ok));
                            secp521r1_scratch_space_destroy(fuzz_ctx, sc);
                        }
                    }
                }
            }
            if (len >= 66) {
                unsigned char raw_sk[66], re_typed[66];
                if (secp521r1_ec_seckey_parse_typed(fuzz_ctx, raw_sk, buf)) {
                    FUZZ_CHECK(secp521r1_ec_seckey_serialize_typed(fuzz_ctx, re_typed, raw_sk) == 1);
                    FUZZ_CHECK(memcmp(re_typed, buf, 66) == 0);
                    if (len >= 98) {
                        secp521r1_keypair kp;
                        secp521r1_pubkey pk;
                        unsigned char sig131[131];
                        secp521r1_schnorrsig_extraparams ep = SECP521R1_SCHNORRSIG_EXTRAPARAMS_INIT;
                        FUZZ_CHECK(secp521r1_keypair_create(fuzz_ctx, &kp, raw_sk) == 1);
                        FUZZ_CHECK(secp521r1_keypair_pub(fuzz_ctx, &pk, &kp) == 1);
                        ep.noncefp = (buf[66] & 1U) ? secp521r1_nonce_function_schnorr_cshake128
                                                    : secp521r1_nonce_function_schnorr_shake128;
                        ep.ndata = (void *)(buf + 66);
                        FUZZ_CHECK(secp521r1_schnorrsig_sign_custom(fuzz_ctx, sig131, buf + 98, len - 98, &kp, &ep) == 1);
                        FUZZ_CHECK(secp521r1_schnorrsig_verify(fuzz_ctx, sig131, buf + 98, len - 98, &pk) == 1);
                        /* Also fuzz BatchVerify accept + mutated-reject paths on valid signed sigs. */
                        {
                            unsigned char sig_mut[131];
                            const unsigned char *bsigs[2];
                            const unsigned char *bmsgs[2];
                            size_t blens[2];
                            const secp521r1_pubkey *bpks[2];
                            secp521r1_scratch_space *sc = secp521r1_scratch_space_create(fuzz_ctx, 32768);
                            bsigs[0] = sig131; bsigs[1] = sig131;
                            bmsgs[0] = buf + 98; bmsgs[1] = buf + 98;
                            blens[0] = len - 98; blens[1] = len - 98;
                            bpks[0] = &pk; bpks[1] = &pk;
                            FUZZ_CHECK(sc != NULL);
                            FUZZ_CHECK(secp521r1_schnorrsig_verify_batch(fuzz_ctx, sc, bsigs, bmsgs, blens, bpks, 2) == 1);
                            memcpy(sig_mut, sig131, 131);
                            sig_mut[buf[67] % 131U] ^= (unsigned char)(1U << (buf[68] & 7U));
                            bsigs[1] = sig_mut;
                            FUZZ_CHECK(secp521r1_schnorrsig_verify_batch(fuzz_ctx, sc, bsigs, bmsgs, blens, bpks, 2) == 0);
                            secp521r1_scratch_space_destroy(fuzz_ctx, sc);
                        }
                    }
                }
            }
            break;
        }
        case 3: {
            /* Recovery parse & recover on arbitrary bytes. */
            if (len >= 132 + 64 + 1) {
                secp521r1_ecdsa_recoverable_signature rsig;
                secp521r1_pubkey pk;
                int recid = (int)(buf[0] & 3U);
                if (secp521r1_ecdsa_recoverable_signature_parse_compact(fuzz_ctx, &rsig, buf + 1, recid)) {
                    if (secp521r1_ecdsa_recover(fuzz_ctx, &pk, &rsig, buf + 133)) {
                        secp521r1_ecdsa_signature sig;
                        FUZZ_CHECK(secp521r1_ecdsa_recoverable_signature_convert(fuzz_ctx, &sig, &rsig) == 1);
                        /* Recovered signature may be high-s; after normalize it MUST verify! */
                        (void)secp521r1_ecdsa_signature_normalize(fuzz_ctx, &sig, &sig);
                        FUZZ_CHECK(secp521r1_ecdsa_verify(fuzz_ctx, &sig, buf + 133, &pk) == 1);
                    }
                }
            }
            break;
        }
        case 4: {
            /* HD extended key parse/serialize round-trip. */
            if (len >= 146) {
                secp521r1_hd_xpriv xp;
                secp521r1_hd_xpub xpub;
                unsigned char out[146];
                if (secp521r1_hd_xpriv_parse(fuzz_ctx, &xp, buf)) {
                    FUZZ_CHECK(secp521r1_hd_xpriv_serialize(fuzz_ctx, out, &xp) == 1);
                    FUZZ_CHECK(memcmp(out, buf, 146) == 0);
                }
                if (secp521r1_hd_xpub_parse(fuzz_ctx, &xpub, buf)) {
                    FUZZ_CHECK(secp521r1_hd_xpub_serialize(fuzz_ctx, out, &xpub) == 1);
                    FUZZ_CHECK(memcmp(out, buf, 146) == 0);
                }
            }
            break;
        }
        case 5: {
            /* MuSig2 pubnonce / aggnonce / partial_sig parse round-trip & keyagg duplicate check. */
            if (len >= 132) {
                secp521r1_musig_pubnonce pn;
                secp521r1_musig_aggnonce an;
                secp521r1_pubkey pk1, pk2, agg;
                secp521r1_musig_keyagg_cache cache;
                unsigned char out[132];
                if (secp521r1_musig_pubnonce_parse(fuzz_ctx, &pn, buf)) {
                    FUZZ_CHECK(secp521r1_musig_pubnonce_serialize(fuzz_ctx, out, &pn) == 1);
                    FUZZ_CHECK(memcmp(out, buf, 132) == 0);
                }
                if (secp521r1_musig_aggnonce_parse(fuzz_ctx, &an, buf)) {
                    FUZZ_CHECK(secp521r1_musig_aggnonce_serialize(fuzz_ctx, out, &an) == 1);
                    FUZZ_CHECK(memcmp(out, buf, 132) == 0);
                    /* Also exercise nonce_process with attacker-supplied aggnonce! */
                    {
                        secp521r1_pubkey gpk1, gpk2, gagg;
                        const secp521r1_pubkey *gpks[2];
                        secp521r1_musig_keyagg_cache gcache;
                        secp521r1_musig_session sess;
                        unsigned char sk1[66], sk2[66];
                        memset(sk1, 0, sizeof(sk1)); sk1[65] = 1;
                        memset(sk2, 0, sizeof(sk2)); sk2[65] = 2;
                        FUZZ_CHECK(secp521r1_ec_pubkey_create(fuzz_ctx, &gpk1, sk1) == 1);
                        FUZZ_CHECK(secp521r1_ec_pubkey_create(fuzz_ctx, &gpk2, sk2) == 1);
                        gpks[0] = &gpk1; gpks[1] = &gpk2;
                        FUZZ_CHECK(secp521r1_musig_pubkey_agg(fuzz_ctx, &gagg, &gcache, gpks, 2) == 1);
                        {
                            int pok = secp521r1_musig_nonce_process(fuzz_ctx, &sess, &an, buf + 132, len - 132, &gcache, NULL);
                            FUZZ_CHECK(pok == 0 || pok == 1);
                        }
                    }
                }
                if (secp521r1_ec_pubkey_parse(fuzz_ctx, &pk1, buf, 66) &&
                    secp521r1_ec_pubkey_parse(fuzz_ctx, &pk2, buf + 66, 66)) {
                    const secp521r1_pubkey *pks[2];
                    pks[0] = &pk1;
                    pks[1] = &pk2;
                    if (secp521r1_ec_pubkey_cmp(fuzz_ctx, &pk1, &pk2) == 0) {
                        /* Duplicate pubkeys MUST be rejected! */
                        FUZZ_CHECK(secp521r1_musig_pubkey_agg(fuzz_ctx, &agg, &cache, pks, 2) == 0);
                    } else {
                        int agg_ok = secp521r1_musig_pubkey_agg(fuzz_ctx, &agg, &cache, pks, 2);
                        (void)agg_ok;
                    }
                }
            }
            if (len >= 66) {
                secp521r1_musig_partial_sig ps;
                unsigned char out[66];
                if (secp521r1_musig_partial_sig_parse(fuzz_ctx, &ps, buf)) {
                    FUZZ_CHECK(secp521r1_musig_partial_sig_serialize(fuzz_ctx, out, &ps) == 1);
                    FUZZ_CHECK(memcmp(out, buf, 66) == 0);
                }
            }
            break;
        }
        case 6: {
            /* Silent Payments tampered prevouts_summary & label parse safety. */
            if (len >= 66) {
                secp521r1_silentpayments_label lbl;
                unsigned char out66[66];
                if (secp521r1_silentpayments_recipient_label_parse(fuzz_ctx, &lbl, buf)) {
                    FUZZ_CHECK(secp521r1_silentpayments_recipient_label_serialize(fuzz_ctx, out66, &lbl) == 1);
                    FUZZ_CHECK(memcmp(out66, buf, 66) == 0);
                }
            }
            if (len >= 203) {
                secp521r1_silentpayments_prevouts_summary ps;
                secp521r1_pubkey pk, tx_out;
                const secp521r1_pubkey *tx_outs[1];
                secp521r1_silentpayments_found_output fo;
                secp521r1_silentpayments_found_output *fos[1];
                unsigned char sk[66];
                uint32_t nf = 0;
                int ok;
                memset(sk, 0, 66); sk[65] = 1;
                FUZZ_CHECK(secp521r1_ec_pubkey_create(fuzz_ctx, &pk, sk) == 1);
                tx_out = pk;
                tx_outs[0] = &tx_out;
                fos[0] = &fo;
                memcpy(ps.data, buf, 203);
                ok = secp521r1_silentpayments_recipient_scan_outputs(fuzz_ctx, fos, &nf, tx_outs, 1, sk, &ps, &pk, NULL, NULL);
                FUZZ_CHECK(nf <= 1);
                (void)ok;
            }
            break;
        }
        default: {
            /* ElligatorSquared decode MUST ALWAYS yield a valid serializable non-infinity point,
             * and ellsq_encode must round-trip back to the identical public key! */
            if (len >= 132) {
                secp521r1_pubkey pk, pk2;
                unsigned char ser66[66], reenc[132], rnd32[32];
                size_t l66 = 66;
                FUZZ_CHECK(secp521r1_ellsq_decode(fuzz_ctx, &pk, buf) == 1);
                FUZZ_CHECK(secp521r1_ec_pubkey_serialize(fuzz_ctx, ser66, &l66, &pk, SECP521R1_EC_PACKED) == 1 && l66 == 66);
                FUZZ_CHECK((ser66[0] & 0xfcU) == 0x08U);
                if (len >= 164) {
                    memcpy(rnd32, buf + 132, 32);
                } else {
                    memcpy(rnd32, buf, 32);
                }
                FUZZ_CHECK(secp521r1_ellsq_encode(fuzz_ctx, reenc, &pk, rnd32) == 1);
                FUZZ_CHECK(secp521r1_ellsq_decode(fuzz_ctx, &pk2, reenc) == 1);
                FUZZ_CHECK(secp521r1_ec_pubkey_cmp(fuzz_ctx, &pk, &pk2) == 0);
            }
            break;
        }
    }
    return 0;
}

#if defined(FUZZ_STANDALONE)
/* Standalone deterministic runner (used when libFuzzer is not linked). */
int main(void) {
    /* Strict DER regression inputs with r = n and r = 2^521 (mapped to 0 on parse). */
    static const uint8_t der_r_eq_n[74] = {
        0x01, 0x30, 0x47, 0x02, 0x42,
        0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
        0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
        0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
        0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f, 0x96, 0x6b, 0x7f, 0xcc,
        0x01, 0x48, 0xf7, 0x09, 0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89,
        0x9c, 0x47, 0xae, 0xbb, 0x6f, 0xb7, 0x1e, 0x91, 0x38, 0x64, 0x09,
        0x02, 0x01, 0x01
    };
    uint8_t der_r_ge_n[74];
    uint8_t buf[512];
    uint64_t s = 0x9e3779b97f4a7c15ULL;
    int iter, i;

    memset(der_r_ge_n, 0, sizeof(der_r_ge_n));
    der_r_ge_n[0] = 0x01;
    der_r_ge_n[1] = 0x30; der_r_ge_n[2] = 0x47;
    der_r_ge_n[3] = 0x02; der_r_ge_n[4] = 0x42;
    der_r_ge_n[5] = 0x02; /* r = 2^521 */
    der_r_ge_n[71] = 0x02; der_r_ge_n[72] = 0x01; der_r_ge_n[73] = 0x01;
    LLVMFuzzerTestOneInput(der_r_eq_n, sizeof(der_r_eq_n));
    LLVMFuzzerTestOneInput(der_r_ge_n, sizeof(der_r_ge_n));

    for (iter = 0; iter < 4000; iter++) {
        size_t n;
        s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
        n = 2 + (size_t)((s * 2685821657736338717ULL) % (sizeof(buf) - 2));
        for (i = 0; i < (int)n; i++) {
            s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
            buf[i] = (uint8_t)((s * 2685821657736338717ULL) >> 56);
        }
        buf[0] = (uint8_t)(iter & 7);
        /* Exercise edge bytes (0x00, 0x10 typed seckey, 0x30 0x81 DER) regularly */
        if ((iter & 31) == 0) {
            memset(buf + 1, 0, n - 1);
        } else if ((iter & 31) == 1 && n >= 3) {
            buf[1] = 0x30; buf[2] = 0x81;
        } else if ((iter & 31) == 2 && n >= 100) {
            buf[1] = 0x10;
        }
        LLVMFuzzerTestOneInput(buf, n);
    }
    if (fuzz_ctx != NULL) {
        secp521r1_context_destroy(fuzz_ctx);
        fuzz_ctx = NULL;
    }
    printf("fuzz_p521 standalone (4000 inputs across all 8 harnesses) PASSED.\n");
    return 0;
}
#endif

# `secp521r1` MuSig2 Module (typed `packed66` + 131B Signatures)

`p521/include/secp521r1_musig.h` implements MuSig2 over NIST P-521 (`secp521r1`)
with bip-schnorr-secp521r1 typed 66-byte public keys (`0x08..0x0B`), 131-byte output
signatures (`0x18..0x1F`), and the tagged SHA-256 256-bit challenge hash
(`"secp521r1-schnorr/challenge"`), while retaining `libp521/v4` length-framed
SHAKE256 session/nonce derivation. Fixed-output KATs are checked in
`p521/src/test_verify.c`.

> **Security-proof caveat (`bip-schnorr-secp521r1`):** Formal MuSig2 security proofs
> (including the black-box reduction of the MuSig2* optimization) assume a
> challenge hash mapping to the full scalar group. At the time of writing, no
> concrete attack against the 256-bit `bip-schnorr-secp521r1` challenge is known, but the
> adapted security proof for `secp521r1` MuSig2 remains open.

## Key Design Differences vs BIP 327 (secp256k1)

- **Full `(x, y)` typed `packed66` public keys:** Every public key and nonce
  component is serialized as 66 bytes (byte 0 = `0x08 | ((y & 1) << 1) | x[520]`,
  bytes 1..65 = `x[1..65]`). No implicit even-`y` negation or x-only parity
  flipping is performed anywhere.
- **Length-framed SHAKE256 (`libp521/v4`):**
  `D(L, tag, in1, ...) = SHAKE256(F("libp521/v4") || F("SHAKE256") || F(tag) || U64_BE(L) || F(in1) || ...)`
  where `F(x) = U64_BE(len(x)) || x`, and `H(tag, ...) = int(D(66, tag, ...)) mod n`.
- **Key aggregation (`musig_pubkey_agg`):**
  - Requires `n >= 2` distinct public keys (rejects duplicate keys per `libp521/v4`).
  - Computes `L = D(64, "musig/list", [pk_0 || pk_1 || ...])`.
  - Key coefficient `a_i = 1` for `i == 1`, and `a_i = H("musig/weight", [L, pk_i])` otherwise.
  - Aggregate key `Q = sum_i a_i * pk_i`.
- **Additive tweaking (`musig_pubkey_ec_tweak_add`):**
  - Updates `Q' = Q + t * G` and accumulates `tweak_acc = tweak_acc + t (mod n)` directly
    (no x-only parity negation).
- **Three nonce generation modes (unified in `secp521r1_musig_nonce_gen`) + deterministic counter variant (`secp521r1_musig_nonce_gen_counter`):**
  1. **Bound (`keyagg_cache != NULL && msg != NULL`):** derives `(k1, k2)` with tags
     `"musig/nonce1"`, `"musig/nonce2"` over framed inputs
     `[session_secrand32, seckey66, packed66(own_pk), L, packed66(agg_pk), msg]`.
  2. **Preprocessed (`keyagg_cache != NULL && msg == NULL`):** derives `(k1, k2)` with tags
     `"musig/pre/nonce1"`, `"musig/pre/nonce2"` over framed inputs
     `[session_secrand32, seckey66, packed66(own_pk), L, packed66(agg_pk)]` before the message is known.
  3. **Early / reserved (`keyagg_cache == NULL && msg == NULL`):** derives `(k1, k2)` with tags
     `"musig/early/nonce1"`, `"musig/early/nonce2"` over framed inputs
     `[session_secrand32, seckey66, packed66(own_pk)]`.
  - `session_secrand32` rejects all-zero input and is unconditionally zeroed on success to
    prevent accidental buffer reuse; `secp521r1_musig_nonce_gen_counter` derives fresh
    `session_secrand32` from a strictly non-repeating `uint64_t` counter via `"musig/counter/rand"`
    over `[be64(cnt), seckey66, extra_in32]`. **CRITICAL:** in preprocessed or early mode
    (`msg == NULL`), repeating `(nonrepeating_cnt, extra_in32)` across sessions for the same
    keypair reproduces identical `(k1, k2)` and causes immediate secret-key recovery.
- **No infinity sentinel in `packed66` aggregate nonces:**
  - Unlike secp256k1 (where `x = 0` is not on the curve, allowing `0x00*33` to serve as a
    BIP 327 infinity sentinel), on NIST P-521 `(0, ±sqrt(b))` **is** a valid curve point
    (typed encoding `0x08 || 0x00^65` or `0x0A || 0x00^65`, while `0x00^66` is invalid).
    Accordingly, `aggnonce` components and effective `R` must be non-infinity points.
- **Best-effort `secnonce` scrubbing, authenticated context binding & MUST NOT copy rule:**
  `secp521r1_musig_partial_sign` unconditionally zeroes the passed `secnonce`
  struct instance (via `secp256k1_memclear_explicit`) before validating other
  arguments, verifies a 16-byte SHAKE256 integrity MAC over `(magic, k1, k2, pk,
  mode, ctx_hash)` (with versioned magic bytes for the pre-release 317-byte
  `secnonce` and 398-byte `session` layouts), and verifies that bound/preprocessed
  commitments over the full `keyagg_cache` (and `msg` in bound mode) match the
  `session`. **CRITICAL:** scrubbing cannot invalidate any copy made by the
  caller, and adaptor points / aggregate nonces are not inputs to `nonce_gen`
  (so context binding does **not** prevent key recovery if a copied `secnonce`
  is reused with a different adaptor point or aggregate nonce). Therefore
  `secp521r1_musig_secnonce` MUST NEVER be copied, serialized, or backed up.
  Note also that `msg != NULL && msglen == 0` selects bound mode for the empty
  message, whereas `msg == NULL && msglen == 0` selects preprocessed/early mode
  (`msg == NULL && msglen != 0` is rejected).
- **Low-level API vs. stateful session wrappers:** Session/nonce SHAKE256
  transcript layouts and framing retain Roasbeef's `libp521/v4` design, while
  point encodings (`0x08..0x0B`), final signatures (131-byte `0x18..0x1F`), and
  the tagged SHA-256 256-bit challenge follow `bip-schnorr-secp521r1` (which
  changes the SHAKE256 transcript input bytes relative to `libp521/v4`). The C
  API mirrors upstream `libsecp256k1`'s stateless low-level model:
  - `secp521r1_musig_nonce_agg` sums the supplied pubnonces without stateful
    per-signer deduplication (callers enforcing one nonce pair per signer must
    track signer slots at the session layer).
  - `secp521r1_musig_partial_sig_agg` returning `1` means ONLY that parsing and
    addition succeeded — callers MUST verify every individual share with
    `secp521r1_musig_partial_sig_verify` (required in MuSig-only builds without
    `ENABLE_MODULE_SCHNORRSIG`), or when `ENABLE_MODULE_SCHNORRSIG` is enabled,
    verify the final signature with `secp521r1_schnorrsig_verify` /
    `secp521r1_adaptor_preverify`.
- **Adaptor signatures:** `secp521r1_musig_nonce_process` accepts an optional
  adaptor point `T` (`R_eff = R + T`, `e = int_from_bytes(SHA256_tagged("secp521r1-schnorr/challenge", packed66(R_eff) || packed66(Q) || msg))`).

# p521: libsecp256k1 API & Security Parity for NIST P-521 (`secp521r1`)

This directory adapts `libsecp256k1` (the rest of this repository, based on
upstream `bitcoin-core/secp256k1` commit `813a75e`, unmodified; see
[UPSTREAM.md](UPSTREAM.md)) to **NIST P-521 (`secp521r1`)** ($p = 2^{521} - 1$,
$a = -3$, cofactor $1$) with the **`bip-schnorr-secp521r1` draft BIP**
typed point/scalar/signature encodings, full `(x, y)` public keys, tagged
SHA-256 256-bit Schnorr challenges, optional cXOF nonce derivation (`xSHA256`,
`cSHAKE128`, block-padded `SHAKE128`), `BatchVerify` with 128-bit ChaCha20
randomizers, zero-`fe_sqrt` ≤261-doubling single verification
(`p521_ecmult_short_a`), Anthropic `crypto-notes` `000002` tangent-coordinate
repeated doubling and 11-point symmetric addition tree, Meloni Co-Z odd
multiples, and `madd-2007-bl` mixed addition.

Every public API symbol is prefixed with `secp521r1_*` (and internal table data
symbols use `p521_*`) so `libsecp256k1` and `libsecp521r1` can be linked and
co-included together in the same C89 or C++ translation unit with zero symbol
or macro collisions.

> **Research / pre-audit code.** While validated against 542 Wycheproof P-521
> ECDSA SHA-512 DER vectors, 318 Wycheproof P-521 ECDSA P1363 compact vectors,
> 662 Wycheproof P-521 ECDH vectors (1,522 Wycheproof vectors total), RFC 6979
> Appendix A.2.7, RFC 8439 §2.3.2 ChaCha20, deterministic `s == 0` ECDSA
> nonce-retry cases, all 103 `bip-schnorr-secp521r1` Schnorr vectors + 13 point vectors,
> fixed-output ECDH/HD/Adaptor/MuSig2/BatchVerify KATs, Valgrind constant-time
> checks, Welch *t*-test statistical timing checks, ASan/UBSan fuzzers, and true
> `EXHAUSTIVE_TEST_ORDER` (7, 17, 61) builds, this library has not yet undergone
> a formal external audit.

## Typed Encodings (`packed66`, Typed Seckeys, 131-Byte Signatures)

Because $p = 2^{521} - 1 < 2^{521}$ fits in 521 bits (66 bytes = 528 bits, leaving
7 spare bits in byte 0), `bip-schnorr-secp521r1` encodes points, scalars, and
signatures with a self-identifying header byte:

- **Public key (`SECP521R1_EC_PACKED`, 66 bytes):** byte 0 is
  `0000 10 [y_0:1] [x_520:0]` (`0x08..0x0B`); bytes 1..65 hold the low 520 bits
  of canonical `x < p`. Any other header byte is rejected.
- **Typed secret key (66 bytes, `secp521r1_ec_seckey_{parse,serialize}_typed`):**
  byte 0 is `0001 0 [d_520:2] 00` (`0x10` or `0x14`); bytes 1..65 hold the low
  520 bits of `1 <= d < n`.
- **Schnorr / Adaptor signature (131 bytes, `SECP521R1_SCHNORRSIG_BYTES`):**
  byte 0 is `0001 1 [s_520:2] [y_R:1] [x_R_520:0]` (`0x18..0x1F`); bytes 1..65
  hold `x(R)[1..65]`; bytes 66..130 hold `s[1..65]`.

Unlike `secp256k1` (where `x = 0` is not on the curve), `(0, ±sqrt(b))` **is** a
valid point on NIST P-521 (`0x08 || 0x00^65` and `0x0A || 0x00^65`), while
**`0x00^66` is invalid** and serves as the zero-fill failure sentinel. All
parsers, serializers, internal loaders, and modules handle `x = 0` points
faithfully and reject zero-initialized structs and non-canonical encodings.

SEC1 67-byte compressed (`0x02`/`0x03`) and 133-byte uncompressed (`0x04`) /
hybrid (`0x06`/`0x07`) encodings are also supported for full interoperability
with Wycheproof, X.509, and RFC 6979.

## Public Headers & Modules

All 10 public C89/C++ headers live in `p521/include/`:

| Header | Contents |
|---|---|
| `secp521r1.h` | Contexts, callbacks, `selftest`, `packed66`/SEC1 keys & tweaks, RFC 6979 SHA-512 ECDSA (strict DER including long-form `0x30 0x81 <L>`, low-s), `sha512`, `tagged_shake256` |
| `secp521r1_preallocated.h` | Caller-managed context memory (`context_preallocated_*`) |
| `secp521r1_ecdh.h` | Constant-time ECDH (default SHAKE256, SHA-512, raw 66B X) |
| `secp521r1_recovery.h` | Recoverable ECDSA signatures (`recid` 0..3) |
| `secp521r1_extrakeys.h` | Full `(x, y)` keypairs & additive tweaking |
| `secp521r1_hd.h` | BIP32-style P-521 HD derivation (64B chaincode, 146B extended keys with codec `0x02` typed `packed66`, `hd/id`; see [doc/hd.md](doc/hd.md)) |
| `secp521r1_schnorrsig.h` | bip-schnorr-secp521r1 131-byte Schnorr (`sign`/`sign_custom` with `xSHA256`, `cSHAKE128`, `SHAKE128`; zero-`fe_sqrt` ≤261-dbl `verify`; `verify_batch` with 128-bit ChaCha20 randomizers) & Adaptor signatures (`presign`/`preverify`/`adapt`/`extract`) |
| `secp521r1_musig.h` | bip-schnorr-secp521r1 MuSig2 (bound/preprocessed/early nonces with context binding, additive tweaking, optional adaptor, 131B output sigs, best-effort `secnonce` scrubbing — **NEVER copy**; see [doc/musig.md](doc/musig.md) for the open 256-bit challenge proof caveat) |
| `secp521r1_silentpayments.h` | BIP 352-style Silent Payments over full `(x, y)` typed `packed66` keys (see [doc/silentpayments.md](doc/silentpayments.md)) |
| `secp521r1_ellsq.h` | 132-byte computationally indistinguishable ElligatorSquared over RFC 9380 Simplified SWU ($Z = -4$) & constant-time `ellsq_xdh` (see [doc/ellsq.md](doc/ellsq.md)) |

## Security Highlights

- **128-bit classical target (`bip-schnorr-secp521r1` Schnorr) / 256-bit hash framing (ancillary modules):**
  Per `bip-schnorr-secp521r1`, Schnorr signatures target 128-bit classical
  SUF-CMA security using tagged **SHA-256** 256-bit challenges
  (`"secp521r1-schnorr/challenge"`) and default `xSHA256` nonce/mask derivation
  (with optional `cSHAKE128` and block-padded `SHAKE128`). `BatchVerify` uses
  128-bit RFC 8439 ChaCha20 randomizers (`<= 2^-128` false-accept probability;
  deterministic offline seed grinding has ~`2^128` cost). ECDSA/RFC 6979 uses
  **SHA-512**, and ECDH/HD/MuSig2 session separation/Silent Payments/EllSq
  retain length-framed **SHAKE256**.
  *MuSig2 caveat:* formal MuSig2 security proofs assume a full-group challenge
  hash; the 256-bit `bip-schnorr-secp521r1` challenge has no known concrete attack, but the
  adapted proof remains open (see [doc/musig.md](doc/musig.md)).
- **Constant-time secret paths:** `9×58` (`uint128`, 3×3 Karatsuba, 54 products) and `21×25`
  (`uint64`, `18×29` 9+9 Karatsuba) Mersenne fields with pure bit-arithmetic
  and `volatile` mask barriers, Bernstein–Yang `modinv64`/`modinv32` (`9×62` /
  `18×30`, with machine-checked `b = 521` termination bounds in
  [doc/safegcd_p521.md](doc/safegcd_p521.md)), constant-time scalar arithmetic,
  Brier–Joye unified $a = -3$ group addition, blinded signed-digit `11×6×8` comb
  (`ecmult_gen`) with Anthropic `000002` 11-point symmetric addition tree
  (`p521_ge_sum_tree11`, `65M + 14S`), and Hamburg 5-bit signed-digit
  `ecmult_const` with proven incomplete-addition prefix
  (`tools/verify_ecmult_const_bounds.py`) plus per-context 128-bit scalar
  (`k + b·n`) and projective coordinate blinding when the context is randomized
  via `secp521r1_context_randomize()` (re-randomize periodically for
  trace-to-trace variation against multi-trace DPA averaging) — verified under
  Valgrind `ctime_tests` and statistical Welch *t*-tests (`make check-timing`).
- **Zero floating-point / strict C89:** Compiles cleanly with `-std=c89
  -pedantic-errors -mgeneral-regs-only -Wall -Wextra -Werror`.
- **Explicit buffer scrubbing & threat-model scope:** Named secret buffers,
  one-shot MuSig2 `secnonce` structs, and once-per-operation blinding/inversion
  state (`zeta`, `zz`, `z2`/`z3`) are wiped via `secp256k1_memclear_explicit`;
  compiler register spills and leaf field/group temporaries are not guaranteed
  to be scrubbed. Matching upstream `libsecp256k1`, physical fault-injection
  resistance is out of scope (Schnorr/adaptor signing does include self-verify
  and recommends non-NULL `aux_rand32`).

## Build, Test & Benchmark

```sh
cd p521
make check                    # core, Wycheproof (542+318+662), RFC 6979, bip-schnorr-secp521r1 (103+13), BatchVerify, exhaustive, link, exports
make check-exhaustive-orders  # true EXHAUSTIVE_TEST_ORDER={7,17,61} on genuine a=-3 curves over F_(2^521-1)
make check-fuzz               # standalone ASan/UBSan fuzzer (4000 inputs across all 8 harnesses)
make check-ctime              # Valgrind constant-time checks across core + all 8 modules
make check-timing             # Dudect-style fixed-vs-random Welch t-test timing checks (9 secret ops)
make check-coverage           # GCC gcov line & branch coverage report on production p521/src
make bench                    # run tests, then apples-to-apples verify_bench & fe_bench vs libsecp256k1
bash ci/check_repro.sh        # verify SHA-256 vectors, proofs, & bit-for-bit generator/table reproducibility
```

See [BENCHMARKING.md](BENCHMARKING.md) for performance details and
[doc/GCP_SETUP.md](doc/GCP_SETUP.md) for ephemeral GCP Spot CI setup.

## Embedded & Low-Stack Targets

`libsecp521r1` requires zero heap allocation across all cryptographic operations
(and zero heap allocation at context creation when using the
`secp521r1_context_preallocated_*` API).

The table below reports **per-function compiled stack frames** (`gcc -O2
-fstack-usage` on x86-64, release build; `-DVERIFY` adds ~0.25 KB, e.g.
`2.75 KB` / `3.07 KB` for `p521_ecmult_const_blinded`) for both the 64-bit
`9×58` and portable 32-bit `21×25` (`-DUSE_FORCE_WIDEMUL_INT64`) field backends,
alongside estimated **peak call-chain stack depth** (including callees):

| Function / Call Chain | `9×58` (`W_A=6`) | `9×58` (`W_A=4`) | `21×25` (`W_A=6`) | `21×25` (`W_A=4`) |
|---|---:|---:|---:|---:|
| `p521_ecmult_verify_antipa` (frame) | `9.7 KB` | `4.9 KB`* | `10.9 KB` | `5.3 KB`* |
| `p521_ecmult_short_a` (frame, bip-schnorr-secp521r1 verify, `SHORT_WINDOW_A ≤ 5`) | `3.7 KB` | `2.8 KB` | `4.0 KB` | `3.0 KB` |
| `p521_ecmult_batch_comb` / `p521_comb_accum_tier` (frame, `BatchVerify` comb) | `1.9 / 1.5 KB` | `1.9 / 1.5 KB` | `1.9 / 1.7 KB` | `1.9 / 1.7 KB` |
| `p521_ecmult_strauss_batch` (frame, `BatchVerify` fallback) | `1.8 KB` | `1.8 KB` | `1.8 KB` | `1.8 KB` |
| `p521_ecmult` (frame) | `5.7 KB` | `3.0 KB` | `6.3 KB` | `3.2 KB` |
| `p521_ecmult_const_blinded` (frame / +`build_table`) | `2.5 / 4.3 KB` | `2.5 / 4.3 KB` | `2.8 / 4.9 KB` | `2.8 / 4.9 KB` |
| `p521_ecmult_multi_simple_var` (frame) | `1.2 KB` | `1.2 KB` | `1.1 KB` | `1.1 KB` |
| **Peak chain: Schnorr verify** (`verify` → `short_a` → `coz`) | `~6.4 KB` | `~5.5 KB` | `~7.0 KB` | `~6.0 KB` |
| **Peak chain: Schnorr sign** (`sign_internal` → self-verify / `ecmult_gen` → `tree11`) | `9.3 KB`† | `9.3 KB` | `10.5 KB`† | `10.5 KB` |
| **Peak chain: BatchVerify** (`verify_batch` → `batch_comb` → `comb_accum_tier` + caller scratch) | `~5.2 KB`* + scratch‡ | `~5.2 KB`* + scratch‡ | `~5.5 KB`* + scratch‡ | `~5.5 KB`* + scratch‡ |
| **Peak chain: MuSig2 partial verify** (`partial_sig_verify` → `verify_eq` → `antipa` → `coz`) | `15.3 KB` | `8.9 KB` | `17.0 KB` | `9.8 KB` |
| **Peak chain: MuSig2 keyagg** (`pubkey_agg` → `simple_var` → `ecmult` → `coz`) | `9.7 KB` | `7.1 KB` | `10.5 KB` | `7.5 KB` |
| **Peak chain: ECDSA verify / recover** (`ecdsa_verify` → `ecmult` → `coz`) | `8.6 KB` | `6.0 KB` | `9.6 KB` | `6.6 KB` |
| **Peak chain: ECDH / `ecmult_const_blinded`** (`blinded` → `build_table` → `coz`) | `~6.1 KB` | `~6.1 KB` | `~6.9 KB` | `~6.9 KB` |

<sub>*At `-DP521_WINDOW_A=4`, GCC inlines `p521_ecmult_verify_antipa` into `p521_schnorr_verify_equation` (`4.9 KB` / `5.3 KB` combined frame). At `-DP521_WINDOW_A=2`, `p521_ecmult_short_a` drops to `2.1 KB` / `2.2 KB`, `p521_ecmult_strauss_batch` to `1.6 KB` / `1.7 KB`, and `p521_ecmult` to `2.4 KB` / `2.5 KB`. †`p521_schnorrsig_sign_internal` self-verifies before returning, and with `SHORT_WINDOW_A ≤ 5` the `ecmult_gen` → `tree11` leg (`9.3 KB` / `10.5 KB`) dominates at all `W_A` (self-verify is `~8.3 KB` / `~9.0 KB` at `W_A=6`, dropping to `~7.4 KB` / `~8.0 KB` at `W_A=4`). ‡`secp521r1_schnorrsig_verify_batch` (`1.7 KB` / `1.9 KB`) → `p521_ecmult_batch_comb` (`1.9 KB`) → `p521_comb_accum_tier` (`1.5 KB` / `1.7 KB`) excludes small leaf callees (e.g. `p521_fe_inv_var`) and uses `~170 KB` min caller scratch on `9×58` (`~189 KB` on `21×25`) for `n_sigs = 64`, opportunistically upsizing to full multi-group table batching at `512 KB`. With `NULL` or undersized scratch, `BatchVerify` falls back to Co-Z Strauss (when scratch holds ≥ 4 points) or single `secp521r1_schnorrsig_verify` (`~8.1 KB` / `~7.2 KB` on `9×58` at `W_A=6`/`4`; `~8.9 KB` / `~7.9 KB` on `21×25` at `W_A=6`/`4`). At the default `W_A=6`, `21×25` MuSig2 partial verify (`17.0 KB`) exceeds 16 KB thread stacks and `9×58` (`15.3 KB` through `coz`, `~16.1 KB` to leaf callees) leaves minimal headroom; use `-DP521_WINDOW_A=4` or `2` on constrained MCUs. `p521_ecmult_const_blinded` keeps `p521_ecmult_const_build_table` and the scalar loops `noinline` so per-function frames stay well under `-Wframe-larger-than=5120` (while total call-chain depth through `coz_odd_multiples_build` is ~6.1 / 6.9 KB). `secp521r1_musig_pubkey_agg` passes `scratch = NULL` to `p521_ecmult_multi_var` (matching upstream `libsecp256k1`), using `p521_ecmult_multi_simple_var`. CI enforces `-Wframe-larger-than=6144` on `-DP521_WINDOW_A=4` (`9×58` and `21×25`) and `-Wframe-larger-than=5120` on `-DP521_WINDOW_A=2` (`9×58` and `21×25`).</sub>

For constrained MCUs and hardware wallets (e.g., 16 KB thread stacks and tight
flash budgets), compile with `-DP521_WINDOW_A=4` (valid range `2..6`; `2` cuts
`p521_ecmult` to `2.4 KB` on `9×58` / `2.5 KB` on `21×25`). To also shrink the precomputed verification `G`
table in flash without modifying tracked sources, pass `ECMULT_WINDOW_SIZE`
directly to `make` (any non-default window automatically generates its matching
table into `$(B)/precomputed_ecmult.c`):

```sh
make -C p521 B=build-emb ECMULT_WINDOW_SIZE=4 CFLAGS="-O2 -DP521_WINDOW_A=4" check
```

> **Note:** `make precompute` regenerates the tracked `src/precomputed_ecmult*.c`
> only at the default `ECMULT_WINDOW_SIZE=13`; for non-default windows it writes
> only to `$(B)/precomputed_ecmult.c` so tracked sources remain untouched. When
> linking `precomputed_ecmult.o` manually outside `Makefile`, pass the same
> `-DECMULT_WINDOW_SIZE=<w>` to both `precompute_ecmult` and every translation
> unit (`./build/precompute_ecmult /path/to/table.c`).

## Credits & Acknowledgments

This library builds directly on the specifications, implementations, and research
of many contributors in the Bitcoin and cryptography communities:

- **Bitcoin Core `libsecp256k1` contributors ([`bitcoin-core/secp256k1`](https://github.com/bitcoin-core/secp256k1)):**
  Upstream library architecture, API design, constant-time testing framework,
  SafeGCD `modinv64`/`modinv32` (Pieter Wuille, Peter Dettman), signed-digit
  comb `ecmult_gen`, extrakeys/MuSig2/Silent Payments/ElligatorSwift modules,
  and verification infrastructure.
- **Draft BIP `bip-schnorr-secp521r1` (CC0-1.0 OR MIT):**
  Tim Ruffing, Pieter Wuille, and Olaoluwa Osuntokun — the 66-byte typed point
  (`0x08..0x0B`), typed secret-key (`0x10`/`0x14`), and 131-byte signature
  (`0x18..0x1F`) encodings, tagged SHA-256 256-bit challenge, `xSHA256` /
  `cSHAKE128` / block-padded `SHAKE128` cXOF nonce derivation, `BatchVerify`
  specification, and the 103 Schnorr + 13 point vendored test vectors (see
  `p521/vectors/SOURCE`).
- **Anthropic Cryptography Notes ([`anthropics/crypto-notes`](https://github.com/anthropics/crypto-notes), `CC0-1.0 OR MIT`):**
  Note `000002-fast-p521-p384` — tangent-coordinate repeated doubling
  (`dbl-tangent-half-3m4s` / `dbl-tangent-last-3m3s`, `p521_gej_tangent_double_n`)
  and the 11-point common-denominator symmetric addition tree (`p521_ge_sum_tree11`,
  `65M + 14S`) adapted for `p521_ecmult_gen` (`11×6×8` comb).
- **Olaoluwa Osuntokun (`Roasbeef`, [`Roasbeef/libp521`](https://github.com/Roasbeef/libp521)):**
  Prior `libp521/v4` design foundations retained in ancillary modules —
  length-framed SHAKE256 domain separation, HD derivation structure, MuSig2
  nonce modes and transcript layout, and adaptor signature structure (now
  updated to `0x08..0x0B` points and 131-byte signatures).
- **Jeff Gardner (`erskingardner`, [`erskingardner/p521-schnorr`](https://github.com/erskingardner/p521-schnorr)):**
  P-521 Schnorr verification optimization techniques and benchmarking baselines
  we studied and adapted here — in particular combining 2D Antipa Half-GCD
  verification with `madd-2007-bl` mixed addition, Co-Z `DBLU`/`ZADDU`
  odd-multiples table construction, and single batched Montgomery inversion.
- **Erik Aronesty (`earonesty`, [`earonesty/libsecp521r1`](https://github.com/earonesty/libsecp521r1), [MIT license](LICENSES/earonesty-libsecp521r1-MIT.txt)):**
  P-521 field multiplication, variable-base blinding, and verification
  methodology adapted here — specifically the `18×29` 9+9 Karatsuba and prior
  4+5 Karatsuba `9×58` field multiplication schedules (`gen_curve.py`; `9×58`
  now uses a 54-product 3×3 Karatsuba schedule), 128-bit scalar
  (`k + b·n`) + projective blinding and proven incomplete-addition prefix bounds
  for variable-base `ecmult_const` (`verify_ecmult_const_bounds.py`), compiler
  mask-reload constant-time barriers, deterministic `s == 0` ECDSA nonce-retry
  testing, Welch *t*-test statistical timing screening (`timing_samples.c` /
  `check_timing.py`), and `gcov` JSON coverage reporting (`check_coverage.py`).
- **Dario Anongba ([`darioAnongba/libp521-rs`](https://github.com/darioAnongba/libp521-rs), MIT license):**
  P-521 `BatchVerify` and field optimization ideas studied and independently
  re-implemented in pure portable C89 here — including batched-affine
  shared-tooth comb multi-scalar multiplication, `globalz` zero-inversion
  table construction, and interleaved square-root evaluation.
- **`rbitcoin-org/libbkcurves` ([`rbitcoin-org/libbkcurves`](https://github.com/rbitcoin-org/libbkcurves)):**
  Shared dual-tree fork architecture, `UPSTREAM.md` blob-hash synchronization
  enforcement, true `EXHAUSTIVE_TEST_ORDER` methodology, and ephemeral GCP Spot
  runner CI infrastructure.
- **Foundational cryptography, standards & test suites:**
  - Antipa, Brown, Gallant, Lambert, Struik, Vanstone (2005) — *Accelerated
    Verification of ECDSA Signatures* (2D Half-GCD verification)
  - Meloni (2007) — *New Point Addition Formulae for ECC Applications* (Co-Z
    `DBLU`/`ZADDU`)
  - Brier & Joye (2002) — *Weierstrass Elliptic Curves and Side-Channel
    Attacks* (unified $a = -3$ addition)
  - Bernstein & Yang (2019) — *Fast constant-time gcd computation and modular
    inversion* (SafeGCD); Pieter Wuille's [`sipa/safegcd-bounds`](https://github.com/sipa/safegcd-bounds)
    invariant convex-hull half-delta termination proof methodology
  - Mike Hamburg (2012) — signed-digit comb and constant-time scalar
    multiplication
  - Mehdi Tibouchi (2014) — *Elligator Squared* (`ePrint 2014/043`)
  - IETF RFC 6979, IETF RFC 9380 (§6.6.2 / §8.4 Simplified SWU for P-521),
    BIP 327 (MuSig2), BIP 352 (Silent Payments), BIP 324 (v2 P2P transport)
  - Google Project Wycheproof — P-521 ECDSA SHA-512 and ECDH test vectors

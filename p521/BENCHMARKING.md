# Benchmarking libsecp521r1

This compares `secp521r1` (NIST P-521) bip-schnorr-secp521r1 Schnorr (single
and `Batch-64`) and ECDSA signature verification against BIP 340 verification
in upstream `libsecp256k1`. Both are built from this repository with the same
compiler, flags, and timing harness.

## What you need

- A C89 compiler: gcc, clang, or MSVC.
  - On 64-bit gcc/clang, `libsecp521r1` uses `__int128` (`9×58` Mersenne limbs
    for $p = 2^{521} - 1$).
  - On 64-bit MSVC (`x64`), it uses upstream's `SECP256K1_INT128_STRUCT`
    (`_umul128`).
  - On 32-bit targets (or when forced with `-DUSE_FORCE_WIDEMUL_INT64`), it
    falls back to the portable 32-bit path (`21×25` Mersenne limbs).
- GNU `make` (`gmake` on the BSDs) and `git` on Unix-like systems. Python is
  not needed for building or running benchmarks.

It is tested on Linux x86-64 (gcc + clang + Valgrind `ctime_tests`), Linux
ARM64, Apple Silicon macOS, Linux 32-bit fallback (`INT64`), and Windows MSVC
(x64 `INT128_STRUCT` and 32-bit `INT64`) by the `p521 bench` GitHub Actions
workflow.

## Run it

```sh
git clone https://github.com/rbitcoin-org/libsecp521r1.git
cd libsecp521r1/p521
./bench.sh
```

The script builds the library, runs the full C test suite (`make check-tests`,
aborting without printing timings if any check fails), runs `verify_bench` and
`fe_bench`, and prints a full report (CPU, OS, compiler, flags, commit, timings)
to stdout (pipe through `tee bench-results-$(hostname).txt` to save a copy).

## Reading the output

Representative `-O3` x86-64 results (`Intel Core Ultra 7 258V`, GCC, portable C89
with standard `__int128` `field_9x58` vs upstream `libsecp256k1` with
`USE_ASM_X86_64` and `ECMULT_WINDOW_SIZE=15`):

```
                        key parse     verify parse+verify    ratio   weight
secp256k1 (BIP 340)          3.38      22.10        25.55     1.00       50
secp521r1 (Schnorr)          9.46      81.76        90.97     3.56      178
secp521r1 (Batch-64)         9.31      32.25        42.00     1.64       82
secp521r1 (ECDSA)            9.30     140.16       148.67     5.82      291

field                                   mul      sqr    inv_var       sqrt   (ns)
secp256k1 upstream field_5x52         13.07    12.55      908.4     3399.4
secp521r1 field_9x58                  23.85    17.91     2156.3     9445.7
```

- **key parse**: decoding a `packed66` public key (includes a 519-squaring
  square root $a^{2^{519}} \bmod (2^{521}-1)$).
- **verify**: verifying a signature against a key that is already parsed.
- **parse+verify**: combined cost per signature check (microseconds).
- **ratio**: `parse+verify` relative to `secp256k1` BIP 340.
- **weight**: `50 × ratio` (equivalent Bitcoin script sigops weight).

## Key P-521 Optimizations

Several of the P-521 verification optimizations below (notably combining 2D
Antipa Half-GCD verification with Co-Z `DBLU`/`ZADDU` odd-multiples tables,
`madd-2007-bl` mixed addition, and single batched Montgomery inversion) were
inspired by and adapted from Jeff Gardner's
[`erskingardner/p521-schnorr`](https://github.com/erskingardner/p521-schnorr)
work alongside upstream `bitcoin-core/secp256k1`, the
`bip-schnorr-secp521r1` draft BIP, and Roasbeef's
[`Roasbeef/libp521`](https://github.com/Roasbeef/libp521) `v4` foundations.

1. **Mersenne $p = 2^{521} - 1$ Karatsuba field arithmetic (`9×58` 3×3 Karatsuba /
   `21×25`→`18×29` 9+9 Karatsuba; `18×29` and prior 4+5 `9×58` adapted from
   [`earonesty/libsecp521r1`](https://github.com/earonesty/libsecp521r1),
   MIT license — see [`LICENSES/earonesty-libsecp521r1-MIT.txt`](LICENSES/earonesty-libsecp521r1-MIT.txt)):**
   Wraparound reduction shifts by `1` bit (`2^522 ≡ 2 (mod p)`), cutting 64-bit
   field multiplication from 81 to 54 limb products (`3×3` Karatsuba with zero
   bias terms at full `MUL_MAG = 8`, `-9%` over 66-product 4+5 Karatsuba on native
   `__int128`), 32-bit portable multiplication from 441 to 243 products
   (`-12%` to `-15%` end-to-end), and square root to 519 squarings with zero
   multiplications.
2. **bip-schnorr-secp521r1 256-bit challenge single-table verify (`p521_ecmult_short_a`):**
   Replaces 2D Antipa Half-GCD on Schnorr verify and adaptor preverify with
   direct `s*G - e*P` using split `G`, a single dynamic Co-Z table for `-P`
   (`SHORT_WINDOW_A = min(WINDOW_A, 5)`), zero-inversion `globalz` scaling,
   and ≤ 261 doublings. Schnorr verify (`secp521r1_schnorrsig_verify`) uses
   **zero field square roots** (Jacobian `x` check + single `fe_inv_var` for
   `y_parity`); `secp521r1_adaptor_preverify` still decompresses `R` via
   `p521_eckey_pubkey_parse_packed` (one square root) to compute `R - T`.
   Antipa Half-GCD remains used for MuSig2 partial sig verify where `e * mu_i`
   may exceed 256 bits.
3. **`BatchVerify` (`secp521r1_schnorrsig_verify_batch`, `Batch-64`):**
   Uses 128-bit RFC 8439 ChaCha20 randomizers, negates points `-R_i`/`-P_i`
   so scalars `+a_i` (≤ 128 bits) and `+(a_i * e_i)` (≤ 384 bits per signature;
   merged duplicate keys may reach 521 bits) stay short,
   decompresses `R_i` via 2-way interleaved square roots
   (`p521_eckey_pubkey_parse_packed_2way`), deduplicates repeated pubkeys via
   `secp256k1_hsort`, and evaluates the MSM via a batched-affine multi-group
   shared-tooth comb (`p521_ecmult_batch_comb`: `3.5M+1S`/entry layer-batched
   paired table builds + zero-copy `5M+1S` indexed Montgomery additions,
   opportunistically upsizing within caller scratch). On x-collision or tight
   scratch, falls back cleanly to Co-Z split-`G` Strauss
   (`p521_ecmult_strauss_batch`, one batched `fe_inv_var` per chunk).
   Algorithmic ideas were studied alongside Anthropic `crypto-notes` `000002`
   and [`darioAnongba/libp521-rs`](https://github.com/darioAnongba/libp521-rs) (MIT).
4. **Anthropic `crypto-notes` `000002` (`CC0-1.0 OR MIT`) tangent doubling & tree11:**
   Uses `dbl-tangent-half-3m4s` / `dbl-tangent-last-3m3s`
   (`p521_gej_tangent_double_n_var` on variable-time `ecmult` / `short_a` with
   isomorphic `E'(z)` `delta = Z^2 * z_sq` support, and on `strauss_batch` with
   `z_sq = NULL`; constant-time `p521_gej_tangent_double_n` on `ecmult_const`),
   plus the 11-point symmetric common-denominator addition tree
   (`p521_ge_sum_tree11`, `65M + 14S`) for `p521_ecmult_gen` (`11×6×8` comb).
5. **2-half precomputed generator tables (`p521_pre_g`, `p521_pre_g_261`):**
   Splits the 521-bit generator scalar $w = w_0 + 2^{261} w_1$ with default
   `ECMULT_WINDOW_SIZE=13` (`590 KB` `.rodata` — smaller than upstream
   `libsecp256k1`'s `1,050 KB` `W=15` table).
6. **Curve $a = -3$ Jacobian doubling (`3M + 5S`) + `madd-2007-bl` (`7M + 4S`)
   mixed addition:** Exploits P-521's $a = -3$ and $Z_2 = 1$ directly.
7. **Affine Co-Z `DBLU` (`3M + 3S`) + Meloni Co-Z `ZADDU` (`4M + 2S`) odd
   multiples tables:** Builds odd multiples tables with zero inversions
   (`globalz`) for Schnorr (`p521_ecmult_short_a`) and ECDSA (`p521_ecmult`),
   and with a single batched Montgomery `fe_inv_var` per chunk/call for
   `BatchVerify` Strauss fallback and variable-base constant-time
   `p521_ecmult_const` (paired with a
   machine-proven `madd-2007-bl` incomplete-addition prefix adapted from
   [`earonesty/libsecp521r1`](https://github.com/earonesty/libsecp521r1),
   MIT license — see [`LICENSES/earonesty-libsecp521r1-MIT.txt`](LICENSES/earonesty-libsecp521r1-MIT.txt)).

## Doing it by hand

```sh
make check                      # full test suite + header/export/sync checks
make check-exhaustive-orders    # true EXHAUSTIVE_TEST_ORDER=7, 17, 61 (-DVERIFY)
make check-fuzz                 # ASan/UBSan standalone fuzzing (8 harnesses)
make check-timing               # Welch t-test statistical timing check (9 secret ops)
make check-coverage             # GCC gcov production line & branch coverage
make bench                      # tests, then verify_bench and fe_bench
make bench CC=clang CFLAGS=-O3  # alternate compiler/flags (run `make clean` first)
./build/verify_bench 100 9      # more iterations and rounds
```

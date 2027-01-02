#!/usr/bin/env python3
"""Generate p521/src/curves/secp521r1.h and secp521r1_field_mul.h.

Derives every field, scalar, modinv, SWU, and curve constant from reference.py
and verifies every magnitude/carry bound analytically before emitting C89 code.

    python3 p521/tools/gen_curve.py
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import reference as ref  # noqa: E402

OUT = os.path.join(HERE, "..", "src", "curves")

# 64-bit layout: 9 x 58-bit limbs (limb 8 is 57 bits: 8*58 + 57 = 521).
# 2^521 == 1 (mod p), 2^(9*58) == 2^522 == 2 (mod p).
L64 = dict(N=9, R=58, TOP=57, FOLD=2)

# 32-bit INT64 fallback layout: 21 x 25-bit limbs (limb 20 is 21 bits: 20*25 + 21 = 521).
# 2^521 == 1 (mod p), 2^(21*25) == 2^525 == 16 (mod p).
L32 = dict(N=21, R=25, TOP=21, FOLD=16)

MAX_MAG = 32
MUL_MAG = 8


def words(v, count, bits=64):
    assert 0 <= v < (1 << (bits * count)), (v, count, bits)
    return [(v >> (bits * i)) & ((1 << bits) - 1) for i in range(count)]


def c_arr(ws, fmt="0x%016xULL"):
    return "{" + ", ".join(fmt % w for w in ws) + "}"


def check_bounds():
    p = ref.P
    assert p == (1 << 521) - 1
    assert 8 * L64["R"] + L64["TOP"] == 521
    assert (1 << (L64["N"] * L64["R"])) % p == L64["FOLD"]
    assert 20 * L32["R"] + L32["TOP"] == 521
    assert (1 << (L32["N"] * L32["R"])) % p == L32["FOLD"]

    # 64-bit 3x3 Karatsuba mul (54 products) & direct sqr (45 products) bounds at MUL_MAG = 8.
    # Unnormalized limbs at magnitude m satisfy limb[i] <= 2 * m * M_i.
    a64 = [2 * MUL_MAG * ((1 << 58) - 1)] * 8 + [2 * MUL_MAG * ((1 << 57) - 1)]
    # Pre-doubled d[i] = 2*a[i] < 2^63; pre-quadrupled q[i] = 4*a[i] < 2^64.
    assert max(4 * x for x in a64) < (1 << 64)
    # 3x3 Karatsuba sum digits s_ij[k] = a[3*i+k] + a[3*j+k] < 2^63:
    sa01 = [a64[k] + a64[k + 3] for k in range(3)]
    sa02 = [a64[k] + a64[k + 6] for k in range(3)]
    sa12 = [a64[k + 3] + a64[k + 6] for k in range(3)]
    assert max(sa01 + sa02 + sa12) < (1 << 63), "64-bit 3x3 Karatsuba sum overflow"

    def mul3(x, y):
        acc3 = [0] * 5
        for ii in range(3):
            for jj in range(3):
                acc3[ii + jj] += x[ii] * y[jj]
        return acc3

    p0 = mul3(a64[0:3], a64[0:3])
    p1 = mul3(a64[3:6], a64[3:6])
    p2 = mul3(a64[6:9], a64[6:9])
    r01 = mul3(sa01, sa01)
    r02 = mul3(sa02, sa02)
    r12 = mul3(sa12, sa12)
    assert max(r01 + r02 + r12) <= (3 << 126), "64-bit 3x3 Karatsuba raw col exceeds 75% of 2^128"
    assert all(r01[k] >= p0[k] + p1[k] for k in range(5))  # algebraic: cross terms >= 0
    assert all(r02[k] >= p0[k] + p2[k] for k in range(5))
    assert all(r12[k] >= p1[k] + p2[k] for k in range(5))
    q01 = [r01[k] - p0[k] - p1[k] for k in range(5)]
    q02 = [r02[k] - p0[k] - p2[k] for k in range(5)]
    q12 = [r12[k] - p1[k] - p2[k] for k in range(5)]
    # Pre-shift bundles fed to (<< 1) / p521_u128_add2 must stay < 2^127.
    assert p1[3] + q02[3] + q12[0] < (1 << 127)
    assert p1[4] + q02[4] + q12[1] < (1 << 127)
    assert q12[2] < (1 << 127)
    assert q12[3] + p2[0] < (1 << 127)
    assert q12[4] + p2[1] < (1 << 127)
    assert p2[2] < (1 << 127) and p2[3] < (1 << 127) and p2[4] < (1 << 127)
    out64 = [
        p0[0] + 2 * (p1[3] + q02[3] + q12[0]),
        p0[1] + 2 * (p1[4] + q02[4] + q12[1]),
        p0[2] + 2 * q12[2],
        p0[3] + q01[0] + 2 * (q12[3] + p2[0]),
        p0[4] + q01[1] + 2 * (q12[4] + p2[1]),
        q01[2] + 2 * p2[2],
        q01[3] + p1[0] + q02[0] + 2 * p2[3],
        q01[4] + p1[1] + q02[1] + 2 * p2[4],
        p1[2] + q02[2],
    ]
    # Verify folded columns match direct schoolbook convolution mod (2^522 - 2)
    # on both worst-case bounds and asymmetric distinct-limb (a != b) vectors.
    def fold_cols(xv, yv):
        def m3(u, v):
            acc3 = [0] * 5
            for ii in range(3):
                for jj in range(3):
                    acc3[ii + jj] += u[ii] * v[jj]
            return acc3
        p0v, p1v, p2v = m3(xv[0:3], yv[0:3]), m3(xv[3:6], yv[3:6]), m3(xv[6:9], yv[6:9])
        s01x = [xv[k] + xv[k + 3] for k in range(3)]
        s01y = [yv[k] + yv[k + 3] for k in range(3)]
        s02x = [xv[k] + xv[k + 6] for k in range(3)]
        s02y = [yv[k] + yv[k + 6] for k in range(3)]
        s12x = [xv[k + 3] + xv[k + 6] for k in range(3)]
        s12y = [yv[k + 3] + yv[k + 6] for k in range(3)]
        q01v = [m3(s01x, s01y)[k] - p0v[k] - p1v[k] for k in range(5)]
        q02v = [m3(s02x, s02y)[k] - p0v[k] - p2v[k] for k in range(5)]
        q12v = [m3(s12x, s12y)[k] - p1v[k] - p2v[k] for k in range(5)]
        return [
            p0v[0] + 2 * (p1v[3] + q02v[3] + q12v[0]),
            p0v[1] + 2 * (p1v[4] + q02v[4] + q12v[1]),
            p0v[2] + 2 * q12v[2],
            p0v[3] + q01v[0] + 2 * (q12v[3] + p2v[0]),
            p0v[4] + q01v[1] + 2 * (q12v[4] + p2v[1]),
            q01v[2] + 2 * p2v[2],
            q01v[3] + p1v[0] + q02v[0] + 2 * p2v[3],
            q01v[4] + p1v[1] + q02v[1] + 2 * p2v[4],
            p1v[2] + q02v[2],
        ]

    for xv, yv in (
        (a64, a64),
        ([11 + 7 * k for k in range(9)], [101 + 13 * k * k for k in range(9)]),
        ([1 << (5 + 5 * k) for k in range(9)], [(1 << 50) - 3 * k - 1 for k in range(9)]),
    ):
        sb64 = [0] * 9
        for ii in range(9):
            for jj in range(9):
                sb64[(ii + jj) % 9] += (2 if ii + jj >= 9 else 1) * xv[ii] * yv[jj]
        assert fold_cols(xv, yv) == sb64, "64-bit 3x3 Karatsuba fold mismatch vs schoolbook"
    carry = 0
    for k in range(9):
        col = carry + out64[k]
        assert col <= (15 << 124), f"64-bit col {k} exceeds 93.75% of 2^128: {col.bit_length()} bits"
        carry = col >> (57 if k == 8 else 58)
    # Final fold in uint128: c += t0; t0 = c & M; c >>= 58; t1 += (uint64_t)c
    c_fold = carry + ((1 << 58) - 1)
    assert c_fold < (1 << 128)
    c_hi = c_fold >> 58
    assert c_hi < (1 << 64)
    # Resulting t1 <= (2^58 - 1) + c_hi must satisfy magnitude 1 (<= 2*(2^58 - 1))
    assert ((1 << 58) - 1) + c_hi <= 2 * ((1 << 58) - 1)
    # Also check 64-bit direct squaring accumulator bound at MUL_MAG = 8 (45 products)
    carry_sq = 0
    for k in range(9):
        col_sq = carry_sq
        for i in range(9):
            for j in range(i, 9):
                if (i + j) % 9 != k:
                    continue
                wrapped = (i + j) >= 9
                mult = (2 if wrapped else 1) * (1 if i == j else 2)
                col_sq += mult * a64[i] * a64[j]
        assert col_sq < (1 << 128), f"64-bit sqr col {k} overflow: {col_sq.bit_length()} bits"
        carry_sq = col_sq >> (57 if k == 8 else 58)
    # Also check neg/add uint64_t limb bound at MAX_MAG = 32 (negate allows m <= 31 -> 2*(m+1) = 64)
    assert 2 * MAX_MAG * ((1 << 58) - 1) < (1 << 64)

    # 32-bit 21x25 -> 18x29 9+9 Karatsuba mul/sqr max uint64_t accumulator bound at MUL_MAG = 8:
    a32 = [2 * MUL_MAG * ((1 << 25) - 1)] * 20 + [2 * MUL_MAG * ((1 << 21) - 1)]
    assert 2 * MAX_MAG * ((1 << 25) - 1) < (1 << 32)
    m29 = (1 << 29) - 1
    m28 = (1 << 28) - 1
    acc = 0
    bits = 0
    out_idx = 0
    for i in range(21):
        acc += a32[i] << bits
        assert acc < (1 << 64), "32-bit pack acc overflow"
        bits += 21 if i == 20 else 25
        while bits >= 29 and out_idx < 17:
            acc >>= 29
            bits -= 29
            out_idx += 1
    assert out_idx == 17 and bits == 28
    pack_carry = acc >> 28
    d29 = [m29 + pack_carry] + [m29] * 16 + [m28]
    xs29 = [d29[i] + d29[i + 9] for i in range(9)]
    assert max(xs29) < (1 << 32)
    # Check 32-bit sqr9 doubled-term shift (x[i] << 1) fits in uint32_t for both halves and sums
    assert (max(d29) << 1) < (1 << 32)
    assert (max(xs29) << 1) < (1 << 32)
    lo29 = [0] * 18
    hi29 = [0] * 18
    sm29 = [0] * 18
    for i in range(9):
        for j in range(9):
            lo29[i + j] += d29[i] * d29[j]
            hi29[i + j] += d29[i + 9] * d29[j + 9]
            sm29[i + j] += xs29[i] * xs29[j]
    assert max(sm29) < (1 << 64), "32-bit Karatsuba sum col overflow"
    cols29 = [0] * 18
    for i in range(9):
        j = i + 9
        ml = sm29[i] - lo29[i] - hi29[i]
        mh = sm29[j] - lo29[j] - hi29[j]
        assert ml >= 0 and mh >= 0
        cols29[i] = lo29[i] + 2 * (hi29[i] + mh)
        cols29[j] = lo29[j] + 2 * hi29[j] + ml
    c29 = 0
    for i in range(18):
        c29 += cols29[i]
        assert c29 < (1 << 64), f"32-bit unpack col {i} overflow"
        c29 >>= (28 if i == 17 else 29)
    # Streaming unpack into 21x25: c29 < 2^35, max residual carry c2 <= 1, r[0] <= M25 + 1 <= 2*M25.
    assert c29 < (1 << 36)
    assert ((1 << 25) - 1) + 1 <= 2 * ((1 << 25) - 1)


def emit_secp521r1_h():
    p = ref.P
    n = ref.N
    nc = (1 << 521) - n
    assert nc.bit_length() == 259
    half_n = (n - 1) // 2
    p_minus_n = p - n
    assert p_minus_n > 0

    # Modinv constants: modulus^{-1} mod 2^62 (and mod 2^30)
    p_inv62 = pow(p, -1, 1 << 62)
    n_inv62 = pow(n, -1, 1 << 62)
    p_inv30 = pow(p, -1, 1 << 30)
    n_inv30 = pow(n, -1, 1 << 30)
    assert (p * p_inv62) % (1 << 62) == 1
    assert (n * n_inv62) % (1 << 62) == 1
    assert (p * p_inv30) % (1 << 30) == 1
    assert (n * n_inv30) % (1 << 30) == 1

    # SWU constants: Z = -4 mod p, exc_x = B / (Z * A) mod p
    swu_z = ref.SWU_Z
    swu_exc_x = (ref.B * pow((swu_z * ref.A) % p, p - 2, p)) % p
    # Also -B/A = B/3 mod p for simplified SWU: x1 = (B/3) * (1 + 1/tv2)
    b_div_3 = (ref.B * pow(3, p - 2, p)) % p
    assert (3 * b_div_3) % p == ref.B

    # Constant-time ecmult_const offset:
    # We use WNAF_SIZE = 4 (window bits = 4, digits in {-15, -13, ..., 15}).
    # Split 521-bit scalar into 131 signed odd 4-bit digits?
    # With 131 digits of 4 bits: sum_{i=0}^{130} d_i * 2^(4*i) covers odd values
    # in [-(2^524 - 1), +(2^524 - 1)]. Shifting by (2^524 - 1)/2? Standard
    # secp256k1 ecmult_const uses odd-only wNAF with skew:
    # For scalar s in [0, n-1], skew = 1 if s even else 0; s' = s + skew (odd).
    # Write s' = sum_{i=0}^{130} d_i * 2^(4*i) with d_i in {+-1, +-3, ..., +-15}
    # Directly via p521_wnaf_const (bitlen = 521 -> 131 buckets)!
    # No GLV offset needed on P-521.

    p_bytes = p.to_bytes(66, "big")

    lines = [
        "/* Generated by p521/tools/gen_curve.py. Do not edit. */",
        "#ifndef P521_CURVE_SECP521R1_H",
        "#define P521_CURVE_SECP521R1_H",
        "",
        "#define P521_FE_BITS 521",
        "#define P521_FE_BYTES 66",
        "#define P521_FE_P_BYTES { " + ", ".join("0x%02x" % b for b in p_bytes) + " }",
        "",
        "#if defined(SECP256K1_WIDEMUL_INT64)",
        f"#define P521_FE_N {L32['N']}",
        f"#define P521_FE_R {L32['R']}",
        f"#define P521_FE_TOP {L32['TOP']}",
        f"#define P521_FE_FOLD {L32['FOLD']}UL",
        "#define P521_FE_WORDS 17 /* 17 x 32-bit storage words */",
        "#define P521_FE_P_LIMBS " + c_arr(words(p, 21, 25), "0x%08xUL"),
        "#define P521_B_LIMBS " + c_arr(words(ref.B, 21, 25), "0x%08xUL"),
        "#define P521_GX_LIMBS " + c_arr(words(ref.GX, 21, 25), "0x%08xUL"),
        "#define P521_GY_LIMBS " + c_arr(words(ref.GY, 21, 25), "0x%08xUL"),
        "#define P521_FE_ORDER_LIMBS " + c_arr(words(n, 21, 25), "0x%08xUL"),
        "#define P521_FE_P_MINUS_ORDER_LIMBS " + c_arr(words(p_minus_n, 21, 25), "0x%08xUL"),
        "#define P521_SWU_EXC_X_LIMBS " + c_arr(words(swu_exc_x, 21, 25), "0x%08xUL"),
        "#define P521_B_DIV_3_LIMBS " + c_arr(words(b_div_3, 21, 25), "0x%08xUL"),
        "#define P521_MODINV32_LIMBS 18",
        "#define P521_MODINV32_P " + c_arr(words(p, 18, 30), "0x%08xL"),
        f"#define P521_MODINV32_P_INV30 0x{p_inv30:08x}UL",
        "#define P521_MODINV32_N " + c_arr(words(n, 18, 30), "0x%08xL"),
        f"#define P521_MODINV32_N_INV30 0x{n_inv30:08x}UL",
        "/* Half-delta SafeGCD bound for b=521: <= 1203 (invariant-hull proof checked by",
        " * p521/tools/verify_safegcd_bound.py; 1201 via sipa/safegcd-bounds/genproofhd.md).",
        " * 43 * 30 = 1290 divsteps (+87 over 1203; see p521/doc/safegcd_p521.md). */",
        "#define P521_MODINV32_CT_ITERS 43",
        "#define P521_MODINV32_MAX_ITERS 55",
        "#else",
        f"#define P521_FE_N {L64['N']}",
        f"#define P521_FE_R {L64['R']}",
        f"#define P521_FE_TOP {L64['TOP']}",
        f"#define P521_FE_FOLD {L64['FOLD']}ULL",
        "#define P521_FE_WORDS 9 /* 9 x 64-bit storage words */",
        "#define P521_FE_P_LIMBS " + c_arr(words(p, 9, 58)),
        "#define P521_B_LIMBS " + c_arr(words(ref.B, 9, 58)),
        "#define P521_GX_LIMBS " + c_arr(words(ref.GX, 9, 58)),
        "#define P521_GY_LIMBS " + c_arr(words(ref.GY, 9, 58)),
        "#define P521_FE_ORDER_LIMBS " + c_arr(words(n, 9, 58)),
        "#define P521_FE_P_MINUS_ORDER_LIMBS " + c_arr(words(p_minus_n, 9, 58)),
        "#define P521_SWU_EXC_X_LIMBS " + c_arr(words(swu_exc_x, 9, 58)),
        "#define P521_B_DIV_3_LIMBS " + c_arr(words(b_div_3, 9, 58)),
        "#define P521_MODINV64_LIMBS 9",
        "#define P521_MODINV64_P " + c_arr(words(p, 9, 62)),
        f"#define P521_MODINV64_P_INV62 0x{p_inv62:016x}ULL",
        "#define P521_MODINV64_N " + c_arr(words(n, 9, 62)),
        f"#define P521_MODINV64_N_INV62 0x{n_inv62:016x}ULL",
        "/* Half-delta SafeGCD bound for b=521: <= 1203 (invariant-hull proof checked by",
        " * p521/tools/verify_safegcd_bound.py; 1201 via sipa/safegcd-bounds/genproofhd.md).",
        " * 22 * 59 = 1298 divsteps (+95 over 1203; see p521/doc/safegcd_p521.md). */",
        "#define P521_MODINV64_CT_ITERS 22",
        "#define P521_MODINV64_MAX_ITERS 28",
        "#endif",
        "",
        "#define P521_SC_BITS 521",
        "#define P521_SC_BYTES 66",
        "#define P521_SC_WORDS 9",
        "#define P521_SC_N " + c_arr(words(n, 9, 64)),
        "#define P521_SC_NC_WORDS 5",
        "#define P521_SC_NC " + c_arr(words(nc, 5, 64)) + " /* 2^521 - n */",
        "#define P521_SC_HALF_N " + c_arr(words(half_n, 9, 64)) + " /* (n - 1) / 2 */",
        "/* 2D Antipa Half-GCD split for generator scalar: w = w0 + w1 * 2^261. */",
        "#define P521_SC_SPLIT_G 261",
        "#define P521_WNAF_LEN 522",
        "#define P521_WNAF_HALF_LEN 265",
        "",
        "#endif /* P521_CURVE_SECP521R1_H */",
        "",
    ]
    return "\n".join(lines)


def emit_mul64():
    """Emit straight-line 9x58 3x3 Karatsuba mul (54 products) and direct sqr (45 products)
    for native __int128 and int128_struct.

    A = A0 + A1*X^3 + A2*X^6, B = B0 + B1*X^3 + B2*X^6 (X = 2^58, X^3 = 2^174, X^9 = 2^522 == 2 mod p).
    Six 3x3 limb products (P0, P1, P2, Q01, Q02, Q12) reduce 64-bit multiplication from
    66 (4+5 Karatsuba) to 54 products with zero bias terms at full MUL_MAG = 8.
    """
    out = []
    # ---- Native __int128 path ----
    out.append("/* 3x3 Karatsuba field multiplication (54 products, X = 2^58, X^9 = 2^522 == 2 mod p).")
    out.append(" * Invariant: at contractual max input magnitude 8 (limbs <= 16*M, top <= 16*MTOP),")
    out.append(" * sum digits stay < 2^63, raw 3x3 columns stay <= 75% of 2^128, cross-product")
    out.append(" * subtractions never underflow, and folded accumulator rows stay <= 93.75% of 2^128.")
    out.append(" * Re-verified analytically in p521/tools/gen_curve.py check_bounds(). */")
    out.append("#if defined(SECP256K1_INT128_NATIVE)")
    out.append("static void p521_fe_mul_inner(uint64_t *r, const uint64_t *a, const uint64_t *b) {")
    out.append("    const uint64_t M = 0x03ffffffffffffffULL;")
    out.append("    const uint64_t MTOP = 0x01ffffffffffffffULL;")
    out.append("    const uint64_t a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3], a4 = a[4],")
    out.append("                   a5 = a[5], a6 = a[6], a7 = a[7], a8 = a[8];")
    out.append("    const uint64_t b0 = b[0], b1 = b[1], b2 = b[2], b3 = b[3], b4 = b[4],")
    out.append("                   b5 = b[5], b6 = b[6], b7 = b[7], b8 = b[8];")
    out.append("    const uint64_t sa01_0 = a0 + a3, sa01_1 = a1 + a4, sa01_2 = a2 + a5;")
    out.append("    const uint64_t sb01_0 = b0 + b3, sb01_1 = b1 + b4, sb01_2 = b2 + b5;")
    out.append("    const uint64_t sa02_0 = a0 + a6, sa02_1 = a1 + a7, sa02_2 = a2 + a8;")
    out.append("    const uint64_t sb02_0 = b0 + b6, sb02_1 = b1 + b7, sb02_2 = b2 + b8;")
    out.append("    const uint64_t sa12_0 = a3 + a6, sa12_1 = a4 + a7, sa12_2 = a5 + a8;")
    out.append("    const uint64_t sb12_0 = b3 + b6, sb12_1 = b4 + b7, sb12_2 = b5 + b8;")
    out.append("    secp256k1_uint128 p0_0, p0_1, p0_2, p0_3, p0_4;")
    out.append("    secp256k1_uint128 p1_0, p1_1, p1_2, p1_3, p1_4;")
    out.append("    secp256k1_uint128 p2_0, p2_1, p2_2, p2_3, p2_4;")
    out.append("    secp256k1_uint128 q01_0, q01_1, q01_2, q01_3, q01_4;")
    out.append("    secp256k1_uint128 q02_0, q02_1, q02_2, q02_3, q02_4;")
    out.append("    secp256k1_uint128 q12_0, q12_1, q12_2, q12_3, q12_4;")
    out.append("    uint64_t t0, t1, t2, t3, t4, t5, t6, t7, t8;")
    out.append("    secp256k1_uint128 c;")
    for idx, off in ((0, 0), (1, 3), (2, 6)):
        for k in range(5):
            terms = [f"(secp256k1_uint128)a{i + off} * b{k - i + off}" for i in range(3) if 0 <= k - i < 3]
            out.append(f"    p{idx}_{k} = {' + '.join(terms)};")
    for tag, i0, i1 in (("01", 0, 1), ("02", 0, 2), ("12", 1, 2)):
        for k in range(5):
            terms = [f"(secp256k1_uint128)sa{tag}_{i} * sb{tag}_{k - i}" for i in range(3) if 0 <= k - i < 3]
            out.append(f"    q{tag}_{k} = {' + '.join(terms)} - (p{i0}_{k} + p{i1}_{k});")
    out.append("    c = p0_0 + ((p1_3 + q02_3 + q12_0) << 1);")
    out.append("    t0 = (uint64_t)c & M; c >>= 58;")
    out.append("    c += p0_1 + ((p1_4 + q02_4 + q12_1) << 1);")
    out.append("    t1 = (uint64_t)c & M; c >>= 58;")
    out.append("    c += p0_2 + (q12_2 << 1);")
    out.append("    t2 = (uint64_t)c & M; c >>= 58;")
    out.append("    c += p0_3 + q01_0 + ((q12_3 + p2_0) << 1);")
    out.append("    t3 = (uint64_t)c & M; c >>= 58;")
    out.append("    c += p0_4 + q01_1 + ((q12_4 + p2_1) << 1);")
    out.append("    t4 = (uint64_t)c & M; c >>= 58;")
    out.append("    c += q01_2 + (p2_2 << 1);")
    out.append("    t5 = (uint64_t)c & M; c >>= 58;")
    out.append("    c += q01_3 + p1_0 + q02_0 + (p2_3 << 1);")
    out.append("    t6 = (uint64_t)c & M; c >>= 58;")
    out.append("    c += q01_4 + p1_1 + q02_1 + (p2_4 << 1);")
    out.append("    t7 = (uint64_t)c & M; c >>= 58;")
    out.append("    c += p1_2 + q02_2;")
    out.append("    t8 = (uint64_t)c & MTOP; c >>= 57;")
    out.append("    c += t0; t0 = (uint64_t)c & M; t1 += (uint64_t)(c >> 58);")
    out.append("    r[0] = t0; r[1] = t1; r[2] = t2; r[3] = t3; r[4] = t4;")
    out.append("    r[5] = t5; r[6] = t6; r[7] = t7; r[8] = t8;")
    out.append("}")
    out.append("")
    out.append("static void p521_fe_sqr_inner(uint64_t *r, const uint64_t *a) {")
    out.append("    const uint64_t M = 0x03ffffffffffffffULL;")
    out.append("    const uint64_t MTOP = 0x01ffffffffffffffULL;")
    out.append("    const uint64_t a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3], a4 = a[4],")
    out.append("                   a5 = a[5], a6 = a[6], a7 = a[7], a8 = a[8];")
    out.append("    const uint64_t d0 = a0 << 1, d1 = a1 << 1, d2 = a2 << 1, d3 = a3 << 1,")
    out.append("                   d5 = a5 << 1, d6 = a6 << 1, d7 = a7 << 1, d8 = a8 << 1;")
    out.append("    const uint64_t q1 = a1 << 2, q2 = a2 << 2, q3 = a3 << 2, q4 = a4 << 2,")
    out.append("                   q5 = a5 << 2, q6 = a6 << 2, q7 = a7 << 2;")
    out.append("    uint64_t t0, t1, t2, t3, t4, t5, t6, t7, t8;")
    out.append("    secp256k1_uint128 c = 0;")
    for k in range(9):
        terms = []
        for i in range(9):
            for j in range(i, 9):
                if (i + j) % 9 != k:
                    continue
                wrapped = (i + j) >= 9
                if i == j:
                    terms.append(f"(secp256k1_uint128){'d' if wrapped else 'a'}{i} * a{j}")
                else:
                    terms.append(f"(secp256k1_uint128){'q' if wrapped else 'd'}{i} * a{j}")
        out.append(f"    c += {' + '.join(terms)};")
        if k < 8:
            out.append(f"    t{k} = (uint64_t)c & M; c >>= 58;")
        else:
            out.append("    t8 = (uint64_t)c & MTOP; c >>= 57;")
    out.append("    c += t0; t0 = (uint64_t)c & M; t1 += (uint64_t)(c >> 58);")
    out.append("    r[0] = t0; r[1] = t1; r[2] = t2; r[3] = t3; r[4] = t4;")
    out.append("    r[5] = t5; r[6] = t6; r[7] = t7; r[8] = t8;")
    out.append("}")
    out.append("#else /* SECP256K1_INT128_STRUCT */")
    # ---- Struct uint128 path (MSVC x64 / portable 64-bit) with 3x3 Karatsuba ----
    out.append("static SECP256K1_INLINE void p521_u128_add(secp256k1_uint128 *r, const secp256k1_uint128 *a) {")
    out.append("    r->lo += a->lo;")
    out.append("    r->hi += a->hi + (r->lo < a->lo);")
    out.append("}")
    out.append("static SECP256K1_INLINE void p521_u128_add2(secp256k1_uint128 *r, const secp256k1_uint128 *a) {")
    out.append("    uint64_t lo2 = a->lo << 1;")
    out.append("    uint64_t hi2 = (a->hi << 1) | (a->lo >> 63);")
    out.append("    r->lo += lo2;")
    out.append("    r->hi += hi2 + (r->lo < lo2);")
    out.append("}")
    out.append("static SECP256K1_INLINE void p521_u128_sub(secp256k1_uint128 *r, const secp256k1_uint128 *a) {")
    out.append("    uint64_t borrow = (r->lo < a->lo);")
    out.append("    r->lo -= a->lo;")
    out.append("    r->hi -= a->hi + borrow;")
    out.append("}")
    out.append("static void p521_fe_mul_inner(uint64_t *r, const uint64_t *a, const uint64_t *b) {")
    out.append("    const uint64_t M = 0x03ffffffffffffffULL;")
    out.append("    const uint64_t MTOP = 0x01ffffffffffffffULL;")
    out.append("    const uint64_t a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3], a4 = a[4],")
    out.append("                   a5 = a[5], a6 = a[6], a7 = a[7], a8 = a[8];")
    out.append("    const uint64_t b0 = b[0], b1 = b[1], b2 = b[2], b3 = b[3], b4 = b[4],")
    out.append("                   b5 = b[5], b6 = b[6], b7 = b[7], b8 = b[8];")
    out.append("    const uint64_t sa01_0 = a0 + a3, sa01_1 = a1 + a4, sa01_2 = a2 + a5;")
    out.append("    const uint64_t sb01_0 = b0 + b3, sb01_1 = b1 + b4, sb01_2 = b2 + b5;")
    out.append("    const uint64_t sa02_0 = a0 + a6, sa02_1 = a1 + a7, sa02_2 = a2 + a8;")
    out.append("    const uint64_t sb02_0 = b0 + b6, sb02_1 = b1 + b7, sb02_2 = b2 + b8;")
    out.append("    const uint64_t sa12_0 = a3 + a6, sa12_1 = a4 + a7, sa12_2 = a5 + a8;")
    out.append("    const uint64_t sb12_0 = b3 + b6, sb12_1 = b4 + b7, sb12_2 = b5 + b8;")
    out.append("    secp256k1_uint128 p0[5], p1[5], p2[5], q01[5], q02[5], q12[5], c;")
    out.append("    uint64_t t0, t1, t2, t3, t4, t5, t6, t7, t8;")
    for idx, off in ((0, 0), (1, 3), (2, 6)):
        for k in range(5):
            pairs = [(i + off, k - i + off) for i in range(3) if 0 <= k - i < 3]
            out.append(f"    secp256k1_u128_mul(&p{idx}[{k}], a{pairs[0][0]}, b{pairs[0][1]});")
            for i, j in pairs[1:]:
                out.append(f"    secp256k1_u128_accum_mul(&p{idx}[{k}], a{i}, b{j});")
    for tag, i0, i1 in (("01", 0, 1), ("02", 0, 2), ("12", 1, 2)):
        for k in range(5):
            pairs = [(i, k - i) for i in range(3) if 0 <= k - i < 3]
            out.append(f"    secp256k1_u128_mul(&q{tag}[{k}], sa{tag}_{pairs[0][0]}, sb{tag}_{pairs[0][1]});")
            for i, j in pairs[1:]:
                out.append(f"    secp256k1_u128_accum_mul(&q{tag}[{k}], sa{tag}_{i}, sb{tag}_{j});")
            out.append(f"    p521_u128_sub(&q{tag}[{k}], &p{i0}[{k}]);")
            out.append(f"    p521_u128_sub(&q{tag}[{k}], &p{i1}[{k}]);")
    out.append("    c = p0[0]; p521_u128_add2(&c, &p1[3]); p521_u128_add2(&c, &q02[3]); p521_u128_add2(&c, &q12[0]);")
    out.append("    t0 = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 58);")
    out.append("    p521_u128_add(&c, &p0[1]); p521_u128_add2(&c, &p1[4]); p521_u128_add2(&c, &q02[4]); p521_u128_add2(&c, &q12[1]);")
    out.append("    t1 = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 58);")
    out.append("    p521_u128_add(&c, &p0[2]); p521_u128_add2(&c, &q12[2]);")
    out.append("    t2 = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 58);")
    out.append("    p521_u128_add(&c, &p0[3]); p521_u128_add(&c, &q01[0]); p521_u128_add2(&c, &q12[3]); p521_u128_add2(&c, &p2[0]);")
    out.append("    t3 = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 58);")
    out.append("    p521_u128_add(&c, &p0[4]); p521_u128_add(&c, &q01[1]); p521_u128_add2(&c, &q12[4]); p521_u128_add2(&c, &p2[1]);")
    out.append("    t4 = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 58);")
    out.append("    p521_u128_add(&c, &q01[2]); p521_u128_add2(&c, &p2[2]);")
    out.append("    t5 = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 58);")
    out.append("    p521_u128_add(&c, &q01[3]); p521_u128_add(&c, &p1[0]); p521_u128_add(&c, &q02[0]); p521_u128_add2(&c, &p2[3]);")
    out.append("    t6 = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 58);")
    out.append("    p521_u128_add(&c, &q01[4]); p521_u128_add(&c, &p1[1]); p521_u128_add(&c, &q02[1]); p521_u128_add2(&c, &p2[4]);")
    out.append("    t7 = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 58);")
    out.append("    p521_u128_add(&c, &p1[2]); p521_u128_add(&c, &q02[2]);")
    out.append("    t8 = secp256k1_u128_to_u64(&c) & MTOP; secp256k1_u128_rshift(&c, 57);")
    out.append("    secp256k1_u128_accum_u64(&c, t0); t0 = secp256k1_u128_to_u64(&c) & M;")
    out.append("    secp256k1_u128_rshift(&c, 58); t1 += secp256k1_u128_to_u64(&c);")
    out.append("    r[0] = t0; r[1] = t1; r[2] = t2; r[3] = t3; r[4] = t4;")
    out.append("    r[5] = t5; r[6] = t6; r[7] = t7; r[8] = t8;")
    out.append("}")
    out.append("")
    out.append("static void p521_fe_sqr_inner(uint64_t *r, const uint64_t *a) {")
    out.append("    const uint64_t M = 0x03ffffffffffffffULL;")
    out.append("    const uint64_t MTOP = 0x01ffffffffffffffULL;")
    out.append("    const uint64_t a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3], a4 = a[4],")
    out.append("                   a5 = a[5], a6 = a[6], a7 = a[7], a8 = a[8];")
    out.append("    const uint64_t d0 = a0 << 1, d1 = a1 << 1, d2 = a2 << 1, d3 = a3 << 1,")
    out.append("                   d5 = a5 << 1, d6 = a6 << 1, d7 = a7 << 1, d8 = a8 << 1;")
    out.append("    const uint64_t q1 = a1 << 2, q2 = a2 << 2, q3 = a3 << 2, q4 = a4 << 2,")
    out.append("                   q5 = a5 << 2, q6 = a6 << 2, q7 = a7 << 2;")
    out.append("    uint64_t t0, t1, t2, t3, t4, t5, t6, t7, t8;")
    out.append("    secp256k1_uint128 c;")
    out.append("    secp256k1_u128_from_u64(&c, 0);")
    for k in range(9):
        for i in range(9):
            for j in range(i, 9):
                if (i + j) % 9 != k:
                    continue
                wrapped = (i + j) >= 9
                if i == j:
                    out.append(f"    secp256k1_u128_accum_mul(&c, {'d' if wrapped else 'a'}{i}, a{j});")
                else:
                    out.append(f"    secp256k1_u128_accum_mul(&c, {'q' if wrapped else 'd'}{i}, a{j});")
        if k < 8:
            out.append(f"    t{k} = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 58);")
        else:
            out.append("    t8 = secp256k1_u128_to_u64(&c) & MTOP; secp256k1_u128_rshift(&c, 57);")
    out.append("    secp256k1_u128_accum_u64(&c, t0); t0 = secp256k1_u128_to_u64(&c) & M;")
    out.append("    secp256k1_u128_rshift(&c, 58); t1 += secp256k1_u128_to_u64(&c);")
    out.append("    r[0] = t0; r[1] = t1; r[2] = t2; r[3] = t3; r[4] = t4;")
    out.append("    r[5] = t5; r[6] = t6; r[7] = t7; r[8] = t8;")
    out.append("}")
    out.append("#endif /* SECP256K1_INT128_NATIVE */")
    return "\n".join(out)


def emit_mul32():
    """Emit unrolled 18x29 9+9 Karatsuba mul (243 products) and sqr (135 products)
    for 32-bit INT64 fallback, with streaming 21x25 <-> 18x29 conversion.

    The 18x29 9+9 Karatsuba schedule is adapted from earonesty/libsecp521r1
    (Copyright (c) 2026 Erik Aronesty, MIT license;
    see p521/LICENSES/earonesty-libsecp521r1-MIT.txt).
    """
    out = [
        "/* 18x29 9+9 Karatsuba field multiplication and squaring adapted from",
        " * earonesty/libsecp521r1 (Copyright (c) 2026 Erik Aronesty, MIT license;",
        " * see p521/LICENSES/earonesty-libsecp521r1-MIT.txt). */",
        "static SECP256K1_INLINE void p521_fe32_pack29(uint32_t d[18], const uint32_t a[21]) {",
        "    uint64_t acc = 0;",
    ]
    bits = 0
    out_idx = 0
    for i in range(21):
        if bits == 0:
            out.append(f"    acc = (uint64_t)a[{i}];")
        else:
            out.append(f"    acc += (uint64_t)a[{i}] << {bits};")
        bits += 21 if i == 20 else 25
        while bits >= 29 and out_idx < 17:
            out.append(f"    d[{out_idx}] = (uint32_t)(acc & 0x1fffffffULL); acc >>= 29;")
            bits -= 29
            out_idx += 1
    out.append("    d[17] = (uint32_t)(acc & 0x0fffffffULL);")
    out.append("    d[0] += (uint32_t)(acc >> 28);")
    out.append("}")
    out.append("")
    out.append("static SECP256K1_INLINE void p521_fe32_unpack25(uint32_t r[21], const uint64_t cols[18]) {")
    out.append("    uint32_t d[18];")
    out.append("    uint64_t c = cols[0], acc;")
    out.append("    d[0] = (uint32_t)(c & 0x1fffffffULL); c >>= 29;")
    for i in range(1, 17):
        out.append(f"    c += cols[{i}]; d[{i}] = (uint32_t)(c & 0x1fffffffULL); c >>= 29;")
    out.append("    c += cols[17]; d[17] = (uint32_t)(c & 0x0fffffffULL); acc = c >> 28;")
    bits = 0
    out_idx = 0
    for i in range(18):
        if bits == 0:
            out.append(f"    acc += (uint64_t)d[{i}];")
        else:
            out.append(f"    acc += (uint64_t)d[{i}] << {bits};")
        bits += 28 if i == 17 else 29
        while bits >= 25 and out_idx < 20:
            out.append(f"    r[{out_idx}] = (uint32_t)(acc & 0x01ffffffULL); acc >>= 25;")
            bits -= 25
            out_idx += 1
    out.append("    r[20] = (uint32_t)(acc & 0x001fffffULL);")
    out.append("    r[0] += (uint32_t)(acc >> 21);")
    out.append("}")
    out.append("")
    out.append("static SECP256K1_INLINE void p521_fe32_mul9(uint64_t out[18], const uint32_t x[9], const uint32_t y[9]) {")
    for k in range(17):
        terms = [f"(uint64_t)x[{i}] * y[{k - i}]" for i in range(9) if 0 <= k - i < 9]
        out.append(f"    out[{k}] = {' + '.join(terms)};")
    out.append("    out[17] = 0;")
    out.append("}")
    out.append("")
    out.append("static SECP256K1_INLINE void p521_fe32_sqr9(uint64_t out[18], const uint32_t x[9]) {")
    for k in range(17):
        terms = []
        for i in range(9):
            j = k - i
            if i <= j < 9:
                if i == j:
                    terms.append(f"(uint64_t)x[{i}] * x[{j}]")
                else:
                    terms.append(f"(uint64_t)(x[{i}] << 1) * x[{j}]")
        out.append(f"    out[{k}] = {' + '.join(terms)};")
    out.append("    out[17] = 0;")
    out.append("}")
    out.append("")
    out.append("static SECP256K1_INLINE void p521_fe32_combine(uint64_t cols[18], const uint64_t lo[18], const uint64_t hi[18], const uint64_t sm[18]) {")
    out.append("    int i;")
    out.append("    for (i = 0; i < 9; i++) {")
    out.append("        int j = i + 9;")
    out.append("        uint64_t ml = sm[i] - lo[i] - hi[i];")
    out.append("        uint64_t mh = sm[j] - lo[j] - hi[j];")
    out.append("        cols[i] = lo[i] + ((hi[i] + mh) << 1);")
    out.append("        cols[j] = lo[j] + (hi[j] << 1) + ml;")
    out.append("    }")
    out.append("}")
    out.append("")
    out.append("static void p521_fe_mul_inner(uint32_t *r, const uint32_t *a, const uint32_t *b) {")
    out.append("    uint32_t x[18], y[18], xs[9], ys[9];")
    out.append("    uint64_t lo[18], hi[18], sm[18], cols[18];")
    out.append("    int i;")
    out.append("    p521_fe32_pack29(x, a);")
    out.append("    p521_fe32_pack29(y, b);")
    out.append("    for (i = 0; i < 9; i++) {")
    out.append("        xs[i] = x[i] + x[i + 9];")
    out.append("        ys[i] = y[i] + y[i + 9];")
    out.append("    }")
    out.append("    p521_fe32_mul9(lo, x, y);")
    out.append("    p521_fe32_mul9(hi, x + 9, y + 9);")
    out.append("    p521_fe32_mul9(sm, xs, ys);")
    out.append("    p521_fe32_combine(cols, lo, hi, sm);")
    out.append("    p521_fe32_unpack25(r, cols);")
    out.append("}")
    out.append("")
    out.append("static void p521_fe_sqr_inner(uint32_t *r, const uint32_t *a) {")
    out.append("    uint32_t x[18], xs[9];")
    out.append("    uint64_t lo[18], hi[18], sm[18], cols[18];")
    out.append("    int i;")
    out.append("    p521_fe32_pack29(x, a);")
    out.append("    for (i = 0; i < 9; i++) {")
    out.append("        xs[i] = x[i] + x[i + 9];")
    out.append("    }")
    out.append("    p521_fe32_sqr9(lo, x);")
    out.append("    p521_fe32_sqr9(hi, x + 9);")
    out.append("    p521_fe32_sqr9(sm, xs);")
    out.append("    p521_fe32_combine(cols, lo, hi, sm);")
    out.append("    p521_fe32_unpack25(r, cols);")
    out.append("}")
    return "\n".join(out)


def main():
    check_bounds()
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "secp521r1.h"), "w") as f:
        f.write(emit_secp521r1_h())
    mul_h = "\n".join([
        "/* Generated by p521/tools/gen_curve.py. Do not edit. */",
        "#ifndef P521_CURVE_SECP521R1_FIELD_MUL_H",
        "#define P521_CURVE_SECP521R1_FIELD_MUL_H",
        "",
        "#if defined(SECP256K1_WIDEMUL_INT64)",
        emit_mul32(),
        "#else",
        emit_mul64(),
        "#endif",
        "",
        "#endif /* P521_CURVE_SECP521R1_FIELD_MUL_H */",
        "",
    ])
    with open(os.path.join(OUT, "secp521r1_field_mul.h"), "w") as f:
        f.write(mul_h)
    print("Generated p521/src/curves/secp521r1.h and secp521r1_field_mul.h cleanly.")


if __name__ == "__main__":
    main()

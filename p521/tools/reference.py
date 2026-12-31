#!/usr/bin/env python3
"""Independent pure-Python reference implementation for NIST P-521 (secp521r1),
the bip-schnorr-secp521r1 Schnorr/packed66 suite (xSHA256, cSHAKE128, SHAKE128),
and the libp521/v4 SHAKE256 protocol helpers (HD, MuSig2, ElligatorSquared).

WARNING: Variable-time pure Python, for specification, code generation, and
test-vector verification only. Do not use with real secret keys.

Protocols implemented:
- NIST P-521 (secp521r1) field, scalar, and short Weierstrass (a = -3) group law
- 66-byte typed point encoding (byte 0 in 0x08..0x0B) & seckey (0x10/0x14)
- 131-byte Schnorr signatures (header 0x18..0x1F) with SHA-256 tagged
  256-bit challenge and xSHA256 / cSHAKE128 / block-padded SHAKE128 cXOFs
- 67-byte compressed & 133-byte uncompressed SEC 1 point encodings
- FIPS 202 SHAKE256 framed domain separation ("libp521/v4" / "SHAKE256")
- ElligatorSquared (RFC 9380 Simplified SWU for P-521, 132-byte uniform codec)
"""

import csv
import hashlib
import os
import struct
from typing import List, Optional, Sequence, Tuple

# ---- NIST P-521 (secp521r1) parameters (SEC 2 / FIPS 186-4) ----------------

P = (1 << 521) - 1
A = P - 3
B = 0x0051953EB9618E1C9A1F929A21A0B68540EEA2DA725B99B315F3B8B489918EF109E156193951EC7E937B1652C0BD3BB1BF073573DF883D2C34F1EF451FD46B503F00
N = 0x01FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFA51868783BF2F966B7FCC0148F709A5D03BB5C9B8899C47AEBB6FB71E91386409
GX = 0x00C6858E06B70404E9CD9E3ECB662395B4429C648139053FB521F828AF606B4D3DBAA14B5E77EFE75928FE1DC127A2FFA8DE3348B3C1856A429BF97E7E31C2E5BD66
GY = 0x011839296A789A3BC0045C8A5FB42C7D1BD998F54449579B446817AFBD17273E662C97EE72995EF42640C550B9013FAD0761353C7086A272C24088BE94769FD16650

BITS = 521
SIZE = 66  # ceil(521 / 8)
N_COMPLEMENT = (1 << 521) - N  # 259-bit gap d = 2^521 - n

Point = Optional[Tuple[int, int]]  # None represents the point at infinity


# ---- Group arithmetic (affine, variable-time) ------------------------------

def is_on_curve(pt: Point) -> bool:
    if pt is None:
        return True
    x, y = pt
    return 0 <= x < P and 0 <= y < P and (y * y - (x * x * x - 3 * x + B)) % P == 0


def point_neg(pt: Point) -> Point:
    if pt is None:
        return None
    x, y = pt
    return (x, (P - y) % P)


def point_add(p1: Point, p2: Point) -> Point:
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        lam = (3 * x1 * x1 - 3) * pow(2 * y1, P - 2, P) % P
    else:
        lam = (y2 - y1) * pow(x2 - x1, P - 2, P) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def point_mul(pt: Point, k: int) -> Point:
    k = k % N
    r: Point = None
    for i in reversed(range(k.bit_length())):
        r = point_add(r, r)
        if (k >> i) & 1:
            r = point_add(r, pt)
    return r


G: Point = (GX, GY)


# ---- Encodings -------------------------------------------------------------

def be66(x: int) -> bytes:
    return x.to_bytes(SIZE, "big")


def int_from_be(b: bytes) -> int:
    return int.from_bytes(b, "big")


def encode_packed(pt: Point) -> bytes:
    """typed 66-byte (bip-schnorr-secp521r1) point encoding.

    Byte 0 is 0x08 | ((y & 1) << 1) | (x >> 520); bytes 1..65 are low 520 bits
    of x in big-endian. Note: 0x08 || 0x00^65 is valid (x = 0, even y); 0x00^66 is invalid.
    """
    assert pt is not None
    x, y = pt
    b = bytearray(be66(x))
    b[0] = 0x08 | ((y & 1) << 1) | (b[0] & 0x01)
    return bytes(b)


def decode_packed(b: bytes) -> Point:
    """Decode a canonical 66-byte typed point, or return None on failure."""
    if len(b) != SIZE or (b[0] & 0xfc) != 0x08:
        return None
    parity = (b[0] >> 1) & 1
    x = ((b[0] & 0x01) << 520) | int_from_be(b[1:])
    if x >= P:
        return None
    rhs = (pow(x, 3, P) - 3 * x + B) % P
    y = pow(rhs, 1 << 519, P)  # (p + 1) / 4 = 2^519
    if (y * y) % P != rhs:
        return None
    if (y & 1) != parity:
        y = P - y
    return (x, y)


def encode_seckey_typed(d: int) -> bytes:
    if not (1 <= d < N):
        raise ValueError("secret key out of range")
    b = bytearray(be66(d))
    b[0] = 0x10 | ((b[0] & 0x01) << 2)
    return bytes(b)


def decode_seckey_typed(b: bytes) -> Optional[int]:
    if len(b) != SIZE or b[0] not in (0x10, 0x14):
        return None
    d = (((b[0] >> 2) & 0x01) << 520) | int_from_be(b[1:])
    return d if 1 <= d < N else None


# ---- bip-schnorr-secp521r1 Schnorr (xSHA256 / cSHAKE128 / SHAKE128) -----------

def _tagged_sha256(tag: bytes, data: bytes) -> bytes:
    th = hashlib.sha256(tag).digest()
    return hashlib.sha256(th + th + data).digest()


def _xsha256_tag(tag: bytes, data: bytes, length: int) -> bytes:
    if len(data) >= (1 << 32):
        raise ValueError("xSHA256 input too large")
    z = struct.pack(">I", len(data)) + data
    out = bytearray()
    ctr = 0
    while len(out) < length:
        out.extend(_tagged_sha256(tag, z + struct.pack(">I", ctr)))
        ctr += 1
    return bytes(out[:length])


def _left_encode(x: int) -> bytes:
    n = 1 if x == 0 else (x.bit_length() + 7) // 8
    return bytes([n]) + x.to_bytes(n, "big")


def _encode_string(s: bytes) -> bytes:
    return _left_encode(len(s) * 8) + s


def _keccak_f1600_bytes(rate: int, domain: int, msg: bytes, outlen: int) -> bytes:
    RC = [
        0x0000000000000001, 0x0000000000008082, 0x800000000000808a, 0x8000000080008000,
        0x000000000000808b, 0x0000000080000001, 0x8000000080008081, 0x8000000000008009,
        0x000000000000008a, 0x0000000000000088, 0x0000000080008009, 0x000000008000000a,
        0x000000008000808b, 0x800000000000008b, 0x8000000000008089, 0x8000000000008003,
        0x8000000000008002, 0x8000000000000080, 0x000000000000800a, 0x800000008000000a,
        0x8000000080008081, 0x8000000000008080, 0x0000000080000001, 0x8000000080008008,
    ]
    ROT = [1, 3, 6, 10, 15, 21, 28, 36, 45, 55, 2, 14, 27, 41, 56, 8, 25, 43, 62, 18, 39, 61, 20, 44]
    PI = [10, 7, 11, 17, 18, 3, 5, 16, 8, 21, 24, 4, 15, 23, 19, 13, 12, 2, 20, 14, 22, 9, 6, 1]
    MASK = (1 << 64) - 1

    def permute(st):
        for r in range(24):
            c = [st[i] ^ st[i + 5] ^ st[i + 10] ^ st[i + 15] ^ st[i + 20] for i in range(5)]
            for i in range(5):
                t = c[(i + 4) % 5] ^ (((c[(i + 1) % 5] << 1) | (c[(i + 1) % 5] >> 63)) & MASK)
                for j in range(0, 25, 5):
                    st[j + i] ^= t
            t = st[1]
            for i in range(24):
                j = PI[i]
                st[j], t = (((t << ROT[i]) | (t >> (64 - ROT[i]))) & MASK), st[j]
            for j in range(0, 25, 5):
                row = st[j:j + 5]
                for i in range(5):
                    st[j + i] ^= (~row[(i + 1) % 5]) & row[(i + 2) % 5]
            st[0] ^= RC[r]

    st = [0] * 25
    pos = 0
    for b in msg:
        st[pos >> 3] ^= b << ((pos & 7) * 8)
        pos += 1
        if pos == rate:
            permute(st)
            pos = 0
    st[pos >> 3] ^= domain << ((pos & 7) * 8)
    st[(rate - 1) >> 3] ^= 0x80 << (((rate - 1) & 7) * 8)
    permute(st)
    out = bytearray()
    while len(out) < outlen:
        for i in range(rate):
            out.append((st[i >> 3] >> ((i & 7) * 8)) & 0xff)
            if len(out) == outlen:
                return bytes(out)
        permute(st)
    return bytes(out)


def _schnorr_cxof(cxof_name: str, tag: bytes, data: bytes) -> bytes:
    if cxof_name == "xSHA256":
        return _xsha256_tag(tag, data, 66)
    if cxof_name == "cSHAKE128":
        prefix = _left_encode(168) + _encode_string(b"") + _encode_string(tag)
        pad = (-len(prefix)) % 168
        return _keccak_f1600_bytes(168, 0x04, prefix + b"\x00" * pad + data, 66)
    if cxof_name == "SHAKE128":
        prefix = bytes([len(tag)]) + tag + b"\x00" * (167 - len(tag))
        return hashlib.shake_128(prefix + data).digest(66)
    raise ValueError(f"unknown cXOF: {cxof_name}")


def schnorr_challenge(r_enc: bytes, pk_enc: bytes, msg: bytes) -> int:
    return int_from_be(_tagged_sha256(b"secp521r1-schnorr/challenge", r_enc + pk_enc + msg))


def schnorr_sign(d: int, msg: bytes, aux32: bytes = b"\x00" * 32, cxof_name: str = "xSHA256") -> bytes:
    assert 1 <= d < N and len(aux32) == 32
    pk_enc = encode_packed(point_mul(G, d))
    mask = _schnorr_cxof(cxof_name, b"secp521r1-schnorr/aux", aux32 + pk_enc)
    t = bytes(a ^ b for a, b in zip(be66(d), mask))
    k_bytes = bytearray(_schnorr_cxof(cxof_name, b"secp521r1-schnorr/nonce", t + pk_enc + msg))
    k_bytes[0] &= 0x01
    k = int_from_be(k_bytes)
    assert 1 <= k < N
    r_enc = encode_packed(point_mul(G, k))
    e = schnorr_challenge(r_enc, pk_enc, msg)
    s = (k + e * d) % N
    sb = be66(s)
    hdr = 0x18 | ((sb[0] & 0x01) << 2) | (r_enc[0] & 0x03)
    return bytes([hdr]) + r_enc[1:] + sb[1:]


def schnorr_verify(pk_enc: bytes, msg: bytes, sig: bytes) -> bool:
    if len(pk_enc) != SIZE or len(sig) != 131 or (sig[0] & 0xf8) != 0x18:
        return False
    pk = decode_packed(pk_enc)
    r_enc = bytes([sig[0] & 0x0b]) + sig[1:66]
    r_pt = decode_packed(r_enc)
    s = (((sig[0] >> 2) & 0x01) << 520) | int_from_be(sig[66:])
    if pk is None or r_pt is None or s >= N:
        return False
    e = schnorr_challenge(r_enc, pk_enc, msg)
    r_chk = point_add(point_mul(G, s), point_mul(pk, N - (e % N)))
    return r_chk is not None and r_chk == r_pt


def encode_sec1_compressed(pt: Point) -> bytes:
    assert pt is not None
    x, y = pt
    return bytes([0x02 | (y & 1)]) + be66(x)


def encode_sec1_uncompressed(pt: Point) -> bytes:
    assert pt is not None
    x, y = pt
    return b"\x04" + be66(x) + be66(y)


def decode_sec1(b: bytes) -> Point:
    if len(b) == 67 and b[0] in (0x02, 0x03):
        x = int_from_be(b[1:])
        if x >= P:
            return None
        rhs = (pow(x, 3, P) - 3 * x + B) % P
        y = pow(rhs, 1 << 519, P)
        if (y * y) % P != rhs:
            return None
        if (y & 1) != (b[0] & 1):
            y = P - y
        return (x, y)
    if len(b) == 133 and b[0] in (0x04, 0x06, 0x07):
        x = int_from_be(b[1:67])
        y = int_from_be(b[67:133])
        if x >= P or y >= P:
            return None
        if b[0] in (0x06, 0x07) and (y & 1) != (b[0] == 0x07):
            return None
        if (y * y - (x * x * x - 3 * x + B)) % P != 0:
            return None
        return (x, y)
    return None


# ---- Roasbeef libp521/v4 SHAKE256 domain separation ------------------------

def _frame(data: bytes) -> bytes:
    return struct.pack(">Q", len(data)) + data


def derive(size: int, tag: str, parts: Sequence[bytes]) -> bytes:
    """D(L, tag, parts) = SHAKE256(F("libp521/v4") || F("SHAKE256") || F(tag) || U64(L) || F(parts...))."""
    h = hashlib.shake_256()
    h.update(_frame(b"libp521/v4"))
    h.update(_frame(b"SHAKE256"))
    h.update(_frame(tag.encode("ascii")))
    h.update(struct.pack(">Q", size))
    for p in parts:
        h.update(_frame(p))
    return h.digest(size)


def hash_to_scalar(tag: str, parts: Sequence[bytes]) -> int:
    """H(tag, parts) = int(D(66, tag, parts)) mod n (528-bit wide draw, TVD ~2^-262.49)."""
    return int_from_be(derive(SIZE, tag, parts)) % N


# ---- MuSig2 (Roasbeef libp521/v4) ------------------------------------------

def musig_keyagg(pks_enc: Sequence[bytes]):
    if len(pks_enc) < 2:
        raise ValueError("need at least 2 participants")
    if len(set(pks_enc)) != len(pks_enc):
        raise ValueError("duplicate participant")
    L = derive(64, "musig/list", [b"".join(pks_enc)])
    Q: Point = None
    weights = []
    for idx, pk_enc in enumerate(pks_enc):
        pt = decode_packed(pk_enc)
        assert pt is not None
        if idx == 1:
            a = 1
        else:
            a = hash_to_scalar("musig/weight", [L, pk_enc])
            if a == 0:
                raise ValueError("zero keyagg weight")
        weights.append(a)
        Q = point_add(Q, point_mul(pt, a))
    if Q is None:
        raise ValueError("aggregate key is infinity")
    return L, Q, weights


# ---- HD derivation (Roasbeef libp521/v4) -----------------------------------

def hd_split(label: str, parts: Sequence[bytes]) -> Tuple[int, bytes]:
    buf = derive(130, label, parts)
    return int_from_be(buf[:66]) % N, buf[66:130]


def hd_master(seed: bytes) -> Tuple[int, bytes]:
    assert 32 <= len(seed) <= 64
    d, cc = hd_split("hd/master", [seed])
    assert d != 0
    return d, cc


def hd_child_priv(d: int, cc: bytes, index: int) -> Tuple[int, bytes]:
    if index >= (1 << 31):
        t, new_cc = hd_split("hd/hardened", [cc, be66(d), struct.pack(">I", index)])
    else:
        pk_enc = encode_packed(point_mul(G, d))
        t, new_cc = hd_split("hd/normal", [cc, pk_enc, struct.pack(">I", index)])
    child_d = (d + t) % N
    assert child_d != 0
    return child_d, new_cc


def hd_child_pub(pt: Point, cc: bytes, index: int) -> Tuple[Point, bytes]:
    assert index < (1 << 31)
    pk_enc = encode_packed(pt)
    t, new_cc = hd_split("hd/normal", [cc, pk_enc, struct.pack(">I", index)])
    child_pt = point_add(pt, point_mul(G, t))
    assert child_pt is not None
    return child_pt, new_cc


# ---- RFC 9380 Simplified SWU for P-521 (Z = -4) ----------------------------
# Over F_{2^521-1}, Z = -4 is a non-square (since p = 3 mod 4, -1 is non-square
# and 4 = 2^2 is square, so -4 is non-square) and g(B / (Z * A)) is a square!

SWU_Z = P - 4


def swu_map(u: int) -> Tuple[int, int]:
    """RFC 9380 Section 6.6.2 Simplified SWU map for P-521 (Z = -4)."""
    u = u % P
    u2 = (u * u) % P
    tv1 = (SWU_Z * u2) % P
    tv2 = (tv1 * tv1 + tv1) % P
    if tv2 == 0:
        x1 = (B * pow((SWU_Z * A) % P, P - 2, P)) % P
    else:
        x1 = ((-B) * (tv2 + 1) * pow((A * tv2) % P, P - 2, P)) % P
    gx1 = (pow(x1, 3, P) + A * x1 + B) % P
    y1 = pow(gx1, 1 << 519, P)
    if (y1 * y1) % P == gx1:
        x, y = x1, y1
    else:
        x2 = (tv1 * x1) % P
        gx2 = (pow(x2, 3, P) + A * x2 + B) % P
        y2 = pow(gx2, 1 << 519, P)
        assert (y2 * y2) % P == gx2
        x, y = x2, y2
    if (u & 1) != (y & 1):
        y = (P - y) % P
    return (x, y)


def ellsq_decode(enc132: bytes) -> Tuple[int, int]:
    """Decode a 132-byte ElligatorSquared encoding: swu_map(u1 mod p) + swu_map(u2 mod p).

    Matches C implementation: if the two SWU points sum to infinity, maps to G so
    decoding is total over all 132-byte inputs.
    """
    assert len(enc132) == 2 * SIZE
    u1 = int_from_be(enc132[:SIZE]) % P
    u2 = int_from_be(enc132[SIZE:]) % P
    pt = point_add(swu_map(u1), swu_map(u2))
    return G if pt is None else pt


# ---- Self-check against SEC 2 + bip-schnorr-secp521r1 vectors -----------------

def check_all() -> None:
    # 1. Curve checks
    assert P.bit_length() == 521 and N.bit_length() == 521
    assert P % 4 == 3
    assert is_on_curve(G)
    assert point_mul(G, N) is None
    # Verify x = 0 IS a valid finite point on P-521 (0x08 || 0x00^65 decodes; 0x00^66 fails!).
    assert decode_packed(b"\x00" * SIZE) is None
    pt0 = decode_packed(b"\x08" + b"\x00" * (SIZE - 1))
    assert pt0 is not None and pt0[0] == 0 and (pt0[1] & 1) == 0 and is_on_curve(pt0)
    assert encode_packed(pt0) == b"\x08" + b"\x00" * (SIZE - 1)
    # Verify SWU Z = -4 satisfies RFC 9380 conditions.
    assert pow(SWU_Z, (P - 1) // 2, P) == P - 1
    x_exc = (B * pow((SWU_Z * A) % P, P - 2, P)) % P
    g_exc = (pow(x_exc, 3, P) + A * x_exc + B) % P
    assert pow(g_exc, (P - 1) // 2, P) == 1
    assert is_on_curve(swu_map(0)) and is_on_curve(swu_map(1)) and is_on_curve(swu_map(P - 1))
    # Also check exceptional SSWU inputs u = +/-1/2 mod p (where Z * u^2 = -1, tv2 = 0).
    inv2 = (P + 1) // 2
    assert is_on_curve(swu_map(inv2)) and is_on_curve(swu_map(P - inv2))

    # 2. Cross-check bip-schnorr-secp521r1 vectors (13 point + 103 Schnorr).
    vec_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "vectors", "bip_schnorr_secp521r1")
    if not os.path.isdir(vec_dir):
        print("secp521r1: curve self-checks passed (no bip_schnorr_secp521r1 vectors dir)")
        return

    with open(os.path.join(vec_dir, "point-test-vectors.csv"), newline="") as f:
        r = csv.reader(f)
        next(r)
        pt_count = 0
        for _, enc_h, x_h, y_h, _ in r:
            pt = decode_packed(bytes.fromhex(enc_h))
            if x_h:
                assert pt is not None and pt == (int(x_h, 16), int(y_h, 16))
                assert encode_packed(pt) == bytes.fromhex(enc_h)
            else:
                assert pt is None
            pt_count += 1

    with open(os.path.join(vec_dir, "test-vectors.csv"), newline="") as f:
        r = csv.reader(f)
        next(r)
        sig_count = 0
        for idx, sk_h, pk_h, cxof_s, aux_h, msg_h, sig_h, res_s, _ in r:
            if sk_h and not pk_h:
                assert decode_seckey_typed(bytes.fromhex(sk_h)) is None
            elif sk_h and pk_h:
                d = decode_seckey_typed(bytes.fromhex(sk_h))
                assert d is not None
                pk_enc = encode_packed(point_mul(G, d))
                assert pk_enc == bytes.fromhex(pk_h), f"vec {idx} pk mismatch"
                sig = schnorr_sign(d, bytes.fromhex(msg_h), bytes.fromhex(aux_h), cxof_s)
                assert sig == bytes.fromhex(sig_h), f"vec {idx} ({cxof_s}) sig mismatch"
                assert schnorr_verify(pk_enc, bytes.fromhex(msg_h), sig) is True
            else:
                expected = (res_s == "TRUE")
                assert schnorr_verify(bytes.fromhex(pk_h), bytes.fromhex(msg_h), bytes.fromhex(sig_h)) is expected, f"vec {idx} verify mismatch"
            sig_count += 1

    print(f"secp521r1: ALL curve, SWU, and bip-schnorr-secp521r1 checks PASSED ({pt_count} point + {sig_count} Schnorr vectors)!")


if __name__ == "__main__":
    check_all()

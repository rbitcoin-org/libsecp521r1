#!/usr/bin/env bash
# Comprehensive Linux/macOS CI driver for libsecp521r1.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT/p521"

CC="${CC:-cc}"
CFLAGS="${CFLAGS:--O2}"

echo "=== [1/6] Default build & full test suite (64-bit / native) ==="
make clean
make CC="$CC" CFLAGS="$CFLAGS" check

echo "=== [2/6] 32-bit portable field_21x25 (USE_FORCE_WIDEMUL_INT64) ==="
make clean
make CC="$CC" CFLAGS="$CFLAGS -DUSE_FORCE_WIDEMUL_INT64" check

echo "=== [3/6] Portable int128_struct (USE_FORCE_WIDEMUL_INT128_STRUCT) ==="
make clean
make CC="$CC" CFLAGS="$CFLAGS -DUSE_FORCE_WIDEMUL_INT128_STRUCT" check

echo "=== [4/6] True EXHAUSTIVE_TEST_ORDER (7, 17, 61) on genuine a=-3 curves ==="
make clean
make CC="$CC" CFLAGS="$CFLAGS" check-exhaustive-orders

echo "=== [5/6] Standalone ASan/UBSan fuzzer ==="
if [ "$(uname -s)" = "Linux" ]; then
    make CC="$CC" check-fuzz
fi

echo "=== [6/6] Constant-time verification under Valgrind (if available) ==="
if command -v valgrind >/dev/null 2>&1 && [ "$(uname -s)" = "Linux" ] && [ "$(uname -m)" = "x86_64" ]; then
    make clean
    make CC="$CC" CFLAGS="-O2 -g" check-ctime
else
    echo "Skipping valgrind ctime_tests on $(uname -s)/$(uname -m)"
fi

echo "=== Checking header & C++ co-inclusion ==="
if command -v c++ >/dev/null 2>&1; then
    c++ -std=c++17 -Wall -Wextra -Werror -I../include -Iinclude -x c++ - -fsyntax-only <<'CPP'
#include "secp256k1.h"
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
int main() { return 0; }
CPP
    echo "C++17 co-inclusion with secp256k1.h PASSED."
fi

echo "p521/ci/ci.sh: ALL CHECKS PASSED."

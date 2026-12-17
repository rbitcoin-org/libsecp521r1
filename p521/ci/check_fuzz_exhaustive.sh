#!/usr/bin/env bash
# Run true EXHAUSTIVE_TEST_ORDER (7, 17, 61) builds + standalone ASan/UBSan fuzzer.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"

make -C p521 check-exhaustive-orders
make -C p521 check-fuzz

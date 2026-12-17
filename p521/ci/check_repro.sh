#!/usr/bin/env bash
# Verify that every generated file under p521/ is byte-for-byte reproducible
# from its checked-in generator scripts and vendored vectors.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"

echo "=== Verifying vendored vector SHA-256 checksums ==="
(cd p521 && sha256sum -c <(grep -E '^[0-9a-f]{64}  ' vectors/SOURCE))

echo "=== Verifying upstream sync manifest ==="
python3 p521/tools/check_upstream_sync.py

echo "=== Verifying public header hygiene ==="
python3 p521/tools/check_headers.py

echo "=== Re-running Python generators and checking git diff ==="
python3 p521/tools/gen_curve.py
python3 p521/tools/gen_testdata.py
python3 p521/tools/gen_wycheproof.py
python3 p521/tools/gen_moduledata.py
python3 p521/tools/gen_exhaustive_groups.py

if ! git diff --exit-code -- p521/src/curves p521/src/testdata; then
    echo "FAIL: generated files drifted from generators!" >&2
    exit 1
fi

echo "=== Re-running C precomputed table generators and checking git diff ==="
make -C p521 precompute
if ! git diff --exit-code -- p521/src/precomputed_ecmult.c p521/src/precomputed_ecmult_gen.c; then
    echo "FAIL: precomputed tables drifted from precompute_ecmult*.c!" >&2
    exit 1
fi

echo "check_repro: ALL GENERATED ARTIFACTS REPRODUCED BIT-FOR-BIT."

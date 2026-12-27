#!/bin/bash
set -euo pipefail
grep -q 'PASS C Cayley' logs/cayley_test.log
grep -q 'COMPRESSED FINISHED' logs/compressed.log
ic=$1
for m in 4 24 6 16 8 22 10 20 12 18 14; do
    ./guard.sh python3 -u src/cayley_batch.py "$m" "$ic" 1024 240 "$((281000+2*m+ic))"
done
echo "CAYLEY $ic FINISHED $(TZ=Asia/Shanghai date -Iseconds)"

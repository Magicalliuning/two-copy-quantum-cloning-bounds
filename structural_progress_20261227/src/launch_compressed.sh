#!/bin/bash
set -euo pipefail
for k in 4 2 3 6 5; do
 for ic in 0 1; do
    ./guard.sh python3 src/compression_attack.py "$k" "$ic" 140 200 "$((279001+10*k+ic))"
 done
done
echo "COMPRESSED FINISHED $(TZ=Asia/Shanghai date -Iseconds)"

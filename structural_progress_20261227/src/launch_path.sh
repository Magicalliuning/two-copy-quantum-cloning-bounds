#!/bin/bash
set -euo pipefail
ic=$1
for m in 8 12 16 24 10 20 6 4; do
    count=16
    if [ "$m" = 8 ] || [ "$m" = 12 ]; then count=32; fi
    ./guard.sh python3 -u src/ratio_path.py "$m" "$ic" "$count" "$((282500+2*m+ic))"
done
echo "RATIO $ic FINISHED $(TZ=Asia/Shanghai date -Iseconds)"


#!/bin/bash
set -euo pipefail
prefix=${1:-joint}
tr=${2:-40}
steps=${3:-220}
base=${4:-272000}
grep -q 'n_neg=1 positive control, complex= 1 best 5.20' logs/joint_test.log
for m in 4 24 6 20 8 22 10 18 12 16 14; do
 for ic in 0 1; do
    seed=$((base+2*m+ic))
    ./guard.sh python3 src/adversary.py "$m" "$ic" "$tr" "$steps" "$seed" "$prefix"
 done
done
echo "$prefix FINISHED $(TZ=Asia/Shanghai date -Iseconds)"

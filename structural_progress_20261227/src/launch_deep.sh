#!/bin/bash
set -euo pipefail
grep -q 'COMPLEX (2,3)' logs/self_gen.log
export RESULT_PREFIX="$PWD/data/deep"
for pair in '2 4' '4 4' '4 4' '2 4' '2 3' '3 3' '3 4' '2 2'; do
 read -r da db <<<"$pair"
 round=${round:-0}
 case "$round" in
    0|1) count=64; steps=360;;
    2|3) count=64; steps=650;;
    *) count=32; steps=400;;
 esac
 seed=$((271300+round))
 ./guard.sh bin/search_gen 3 "$da" "$db" 1 "$count" "$steps" "$seed"
 round=$((round+1))
done
echo "DEEP FINISHED $(TZ=Asia/Shanghai date -Iseconds)"

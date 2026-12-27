#!/bin/bash
set -euo pipefail
for c in 0 1; do
  ./guard.sh src/cc.sh -fPIC -shared -DCOMPLEX="$c" -Wall -Wextra src/cayley_joint.c -o bin/cayley"$c".so
done
echo "CAYLEY BUILT $(TZ=Asia/Shanghai date -Iseconds)"

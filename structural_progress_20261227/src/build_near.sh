#!/bin/bash
set -euo pipefail
./guard.sh src/cc.sh -Wall -Wextra -Werror -fPIC -shared src/near_schur.c /usr/lib/x86_64-linux-gnu/libgmp.so.10 -o bin/near_schur.so
echo "NEAR SCHUR BUILT $(TZ=Asia/Shanghai date -Iseconds)"

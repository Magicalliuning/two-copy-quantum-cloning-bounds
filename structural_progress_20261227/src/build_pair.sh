#!/bin/bash
set -euo pipefail
./guard.sh src/cc.sh -fPIC -shared -Wall -Wextra -Werror src/pair_det.c -o bin/pair_det.so
echo "PAIR DETERMINANT BUILT $(TZ=Asia/Shanghai date -Iseconds)"

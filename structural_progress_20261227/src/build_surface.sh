#!/bin/bash
set -euo pipefail
./guard.sh src/cc.sh -fPIC -shared -Wall -Wextra -Werror src/curvature_surface.c -o bin/curvature_surface.so
echo "CURVATURE TENSOR BUILT $(TZ=Asia/Shanghai date -Iseconds)"

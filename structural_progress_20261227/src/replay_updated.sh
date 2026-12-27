#!/bin/bash
# Strict input readers, coefficient bounds, independent output checks.
set -eu
export TZ=Asia/Shanghai
step() {
    local code=0
    echo "START $(TZ=Asia/Shanghai date -Iseconds) $*"
    ./guard.sh python3 -u "src/$1.py" "${@:2}" || code=$?
    echo "EXIT $code $(TZ=Asia/Shanghai date -Iseconds) $*"
    return "$code"
}
step phase_support
step exact_physical_dual
step bell_schur
step exact_curvature
step e_variance_support
step eg_support
step refined_constants
step coverage_table --check
echo "UPDATED FINISHED $(TZ=Asia/Shanghai date -Iseconds)"

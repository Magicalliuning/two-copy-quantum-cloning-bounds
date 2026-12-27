#!/bin/bash
# Additional slot-local sequential audits. No new optimization or compiler work.
set -euo pipefail
export TZ=Asia/Shanghai
step() {
    local result=0
    echo "START $(TZ=Asia/Shanghai date -Iseconds) $*"
    ./guard.sh python3 -u "src/$1.py" "${@:2}" || result=$?
    echo "EXIT $result $(TZ=Asia/Shanghai date -Iseconds) $*"
    return "$result"
}
case "${1:-extra}" in
    extra)
        step collision_kernel --objects
        step exact_collision --objects
        step collision_audit
        step exact_singlet
        step singlet_audit
        step exact_ratio_axis
        step exact_ratio_gate
        step exact_four
        step exact_four audit
        step report_tables
        ;;
    sweep)
        step exact_near test
        step exact_near group 0 2
        step exact_near group 1 2
        step exact_near checks/lift_opposite.npz checks/lift_original.npz
        ;;
    saved)
        step report_tables
        step report_polar
        ;;
    *) echo "invalid group" >&2; exit 2;;
esac
echo "EXTENDED ${1:-extra} FINISHED $(TZ=Asia/Shanghai date -Iseconds)"


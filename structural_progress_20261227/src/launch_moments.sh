#!/bin/bash
# Isolated generation of the selected supporting planes and their exact checks.
set -eu
export TZ=Asia/Shanghai
one() {
    local tag="$1" a="$2" b="$3" err="$4"
    echo "START $tag $(TZ=Asia/Shanghai date -Iseconds)"
    ./guard.sh python3 -u src/moment_phase.py "$tag" 5 "$a" "$b" >"logs/moment_fit_$tag.log" 2>&1
    ./guard.sh python3 -u src/exact_moment.py "checks/moment_$tag.json" "$err" >"logs/exact_moment_$tag.log" 2>&1
    ./guard.sh python3 -u src/moment_audit.py "checks/moment_$tag.json" "$err" >"logs/audit_moment_$tag.log" 2>&1
    echo "EXIT 0 $tag $(TZ=Asia/Shanghai date -Iseconds)"
    tail -n 2 "logs/exact_moment_$tag.log"
    tail -n 1 "logs/audit_moment_$tag.log"
}
one v25 0.25 -0.45 1/200000
one t18 -0.18 0 1/200000
echo "FINISHED $(TZ=Asia/Shanghai date -Iseconds)"


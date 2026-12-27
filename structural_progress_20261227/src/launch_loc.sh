#!/bin/bash
set -euo pipefail
export TZ=Asia/Shanghai
trial() {
    local tag="$1" a="$2" g="$3" e="$4" err="$5"
    echo "START $(TZ=Asia/Shanghai date -Iseconds) $tag"
    ./guard.sh python3 -u src/localizer.py "$tag" 6 "$a" "$g" "$e" >"logs/loc_fit_$tag.log" 2>&1
    ./guard.sh python3 -u src/exact_localizer.py "checks/loc_$tag.json" "$err" >"logs/exact_loc_$tag.log" 2>&1
    ./guard.sh python3 -u src/localizer_audit.py "checks/loc_$tag.json" "$err" >"logs/loc_audit_$tag.log" 2>&1
    echo "EXIT 0 $(TZ=Asia/Shanghai date -Iseconds) $tag"
    grep 'PASS conditional' "logs/exact_loc_$tag.log"
    tail -1 "logs/loc_audit_$tag.log"
}
trial "$@"


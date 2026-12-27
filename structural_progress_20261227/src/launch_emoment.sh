#!/bin/bash
# Independent of the C searches. Generate and then test a physical supporting plane.
set -euo pipefail
export TZ=Asia/Shanghai
tag=$1
err=$2
shift 2
echo "START $(TZ=Asia/Shanghai date -Iseconds) $tag $err $*"
./guard.sh python3 -u src/moment_phase.py "$tag" 6 "$@" >"logs/moment_fit_$tag.log" 2>&1
./guard.sh python3 -u src/exact_moment.py "checks/moment_$tag.json" "$err" >"logs/exact_moment_$tag.log" 2>&1
./guard.sh python3 -u src/moment_audit.py "checks/moment_$tag.json" "$err" >"logs/audit_moment_$tag.log" 2>&1
echo "EXIT 0 $(TZ=Asia/Shanghai date -Iseconds) $tag"
tail -n 2 "logs/exact_moment_$tag.log"
tail -n 1 "logs/audit_moment_$tag.log"

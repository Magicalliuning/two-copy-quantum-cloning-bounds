#!/bin/bash
# A slightly larger rational coefficient classifies equality for 89/500.
set -euo pipefail
export TZ=Asia/Shanghai
tag=k_3561_20000
json=checks/split_$tag.json
if test "${1:-check}" = generate; then
    test ! -f "$json" && test ! -f "tmp/split_fit_$tag.npz" || exit 2
    ./guard.sh python3 -u src/split_refit.py k 3561/20000 >"logs/split_refit_$tag.log" 2>&1
    grep '^projective margin' "logs/split_refit_$tag.log"
    ./guard.sh python3 -u src/split_point.py "$tag" >"logs/split_point_$tag.log" 2>&1
    tail -n 3 "logs/split_point_$tag.log"
fi
sha256sum "$json"
step() {
   local name=$1
   shift
   echo "START $(date -Iseconds) $name $*"
   ./guard.sh python3 -u src/"$name".py "$@" >"logs/${name}_$tag.log" 2>&1
   tail -n 2 "logs/${name}_$tag.log"
   echo "EXIT 0 $(date -Iseconds) $name $*"
}
step exact_split "$json" --tamper
step split_charpoly "$json"
step split_audit "$json"
echo "STRICT SPLIT FINISHED $(date -Iseconds)"

#!/bin/bash
# Recheck the actual integer files used by the two all-slope proofs.
set -eu
export TZ=Asia/Shanghai
case "${1:?use a or b}" in
  a) set -- gup ev92 p40 n12 n12h n24l n40 n40h n80;;
  b) set -- lowmix p15 p70 n12l n24 n24h n40l n60;;
  *) exit 2;;
esac
step() {
    local code=0
    echo "START $(TZ=Asia/Shanghai date -Iseconds) $*"
    ./guard.sh python3 -u "src/$1.py" "${@:2}" || code=$?
    echo "EXIT $code $(TZ=Asia/Shanghai date -Iseconds) $*"
    return "$code"
}
for key in "$@"
do
    case $key in
      ev92|lowmix) eps=1/100000;;
      p40) eps=1/10000;;
      *) eps=1/40000;;
    esac
    file=checks/moment_$key.json
    sha256sum "$file"
    step exact_moment "$file" "$eps"
    step moment_audit "$file" "$eps"
done
echo "AFFINE FINISHED $(TZ=Asia/Shanghai date -Iseconds) $*"

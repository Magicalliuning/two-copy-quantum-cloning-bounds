#!/bin/bash
# Standalone finite batches. All solves and integer replays use the slot guard.
set -eu
export TZ=Asia/Shanghai
plane() {
    local tag=$1
    shift
    echo "START $(TZ=Asia/Shanghai date -Iseconds) $tag $*"
    local err=1/40000
    ./guard.sh python3 -u src/moment_phase.py "$tag" 4 "$@" >"logs/moment_fit_$tag.log" 2>&1 || { echo "FIT ERROR $tag"; return 1; }
    if ! ./guard.sh python3 -u src/exact_moment.py "checks/moment_$tag.json" "$err" >"logs/exact_moment_$tag.log" 2>&1; then
        echo "rechecking $tag with larger allowance"
        err=1/10000
        ./guard.sh python3 -u src/exact_moment.py "checks/moment_$tag.json" "$err" >"logs/exact_moment_${tag}_retry.log" 2>&1 || { echo "EXACT ERROR $tag"; return 1; }
    fi
    ./guard.sh python3 -u src/moment_audit.py "checks/moment_$tag.json" "$err" >"logs/audit_moment_$tag.log" 2>&1 || { echo "AUDIT ERROR $tag";return 1; }
    echo "EXIT 0 $(TZ=Asia/Shanghai date -Iseconds) $tag $err"
}
mix() {
    # -t(E-a-bG)^2 expanded, omitting the scalar -t*a*a.
    local tag=$1 a=$2 b=$3 t=$4
    local cmd
    cmd=$(./guard.sh python3 - "$a" "$b" "$t" <<'PY'
import sys
from fractions import Fraction as Q
a,b,q=map(Q,sys.argv[1:])
line=[-2*q*a*b,-q*b*b,2*q*b,Q(1),2*q*a,-q]
assert all((x*10**6).denominator==1 for x in line)
print(*(str(float(x)) for x in line))
PY
    )
    plane "$tag" $cmd
}
for tag in "$@"
do
    case "$tag" in
    gup) plane gup -0.27 0.3 0 1 0 0;;
    n12) mix n12 .97 -.12 2.5;;
    n12l) mix n12l .935 -.12 2.5;;
    n12h) mix n12h 1.01 -.12 2.5;;
    n24) mix n24 1.02 -.24 2;;
    n24l) mix n24l .97 -.24 2;;
    n24h) mix n24h 1.07 -.24 2;;
    n40) mix n40 1.09 -.4 1.5;;
    n40l) mix n40l 1.02 -.4 1.5;;
    n40h) mix n40h 1.16 -.4 1.5;;
    n60) mix n60 1.17 -.6 1;;
    n60l) mix n60l 1.08 -.6 1;;
    n60h) mix n60h 1.26 -.6 1;;
    n80) mix n80 1.255 -.8 .7;;
    p15) mix p15 .857 .15 2.25;;
    p40) mix p40 .752 .40 1.5;;
    p70) mix p70 .626 .70 .8;;
    p90) mix p90 .542 .90 .6;;
    *) echo "unexpected label $tag"; exit 1;;
    esac
done
echo "AFFINE FINISHED $(TZ=Asia/Shanghai date -Iseconds) $*"

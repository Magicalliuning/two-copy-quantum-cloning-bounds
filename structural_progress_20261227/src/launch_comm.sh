#!/bin/bash
set -eu
export TZ=Asia/Shanghai
for p in "$@"
do
    IFS=: read -r tag var coef err <<<"$p"
    t="logs/comm_$tag.log"
    echo "START $(date -Iseconds) $p" | tee "$t"
    ./guard.sh python3 -u src/commutator.py "$tag" "$var" "$coef" 6 >"logs/fit_comm_$tag.log" 2>&1
    tail -n 1 "logs/fit_comm_$tag.log" | tee -a "$t"
    flag=0
    ./guard.sh python3 -u src/exact_commutator.py "checks/comm_$tag.json" "$err" >"logs/exact_comm_$tag.log" 2>&1 || flag=$?
    tail -n 2 "logs/exact_comm_$tag.log" | tee -a "$t"
    if (( flag == 0 ))
    then
        ./guard.sh python3 -u src/comm_audit.py "checks/comm_$tag.json" "$err" >"logs/audit_comm_$tag.log" 2>&1 || flag=$?
        tail -n 1 "logs/audit_comm_$tag.log" | tee -a "$t"
    fi
    echo "EXIT $flag $(date -Iseconds) $p" | tee -a "$t"
done

#!/bin/bash
# Use the already exported integer multipliers. No optimization.
set -eu
export TZ=Asia/Shanghai
name=$1
eps=$2
case $name in
    two|three) ;;
    *) exit 2;;
esac
file=checks/phase_${name}_refined.json
echo "START $(date -Iseconds) $name $eps"
sha256sum "$file"
./guard.sh python3 -u src/exact_phase.py "$file" "$eps"
./guard.sh python3 -u src/phase_audit.py "$file" "$eps"
echo "MULTIPHASE FINISHED $(date -Iseconds) $name $eps"

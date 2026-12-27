#!/bin/bash
# Slot-local replay, sequential within each selected group. Requires guard.sh.
set -euo pipefail
export TZ=Asia/Shanghai
runcheck() {
    echo "START $(TZ=Asia/Shanghai date -Iseconds) $*"
    local code=0
    ./guard.sh python3 -u "src/$1.py" "${@:2}" || code=$?
    echo "EXIT $code $(TZ=Asia/Shanghai date -Iseconds) $*"
    if [ "$code" != 0 ]; then return "$code"; fi
}
section=${1:-all}
case "$section" in
basic)
    runcheck exact_cubic
    runcheck port_certificate
    runcheck exact_frames
    runcheck rank1
    runcheck exact_hessian --objects --tamper
    runcheck hessian_gap --objects
    runcheck exact_isolation
    runcheck exact_corridor
    runcheck exact_lift_bound
    runcheck exact_physical_dual
    runcheck exact_planes
    runcheck exact_projection checks/proj_flat1.json checks/proj_free.json checks/proj_spread1.12.json checks/proj_spread1.134.json checks/proj_spread1.14.json
    runcheck exact_k2
    runcheck exact_k2gap
    runcheck exact_control_kernel
    ;;
phase)
    for plane in final mhi vhi vlo; do
        e=3/2000000
        if [ "$plane" = mhi ] || [ "$plane" = vhi ]; then e=3/1000000; fi
        runcheck exact_phase "checks/phase_$plane.json" "$e"
    done
    runcheck phase_tamper
    runcheck phase_support
    ;;
pair)
    runcheck pair_polynomial
    runcheck exact_pair
    runcheck pair_polynomial 1/25
    runcheck exact_pair 1/25
    ;;
ratio)
    runcheck exact_ratio
    runcheck exact_ratio_axis
    runcheck exact_ratio_gate
    ;;
numeric)
    runcheck control_audit
    runcheck structural_checks
    runcheck corridor_checks
    runcheck transfer_check
    runcheck pair_hess
    runcheck pair_loss
    for plane in final mhi vhi vlo; do
        e=3/2000000
        if [ "$plane" = mhi ] || [ "$plane" = vhi ]; then e=3/1000000; fi
        runcheck phase_audit "checks/phase_$plane.json" "$e"
    done
    ;;
all)
    for group in basic phase pair ratio numeric; do bash "$0" "$group"; done
    ;;
*) echo "unknown section: $section" >&2; exit 2;;
esac
echo "REPLAY $section FINISHED $(TZ=Asia/Shanghai date -Iseconds)"


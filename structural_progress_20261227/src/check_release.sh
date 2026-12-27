#!/bin/bash
# Run via guard.sh, inside the specified isolated work copy.
# A returned package must have precisely the files declared in the manifest.
set -euo pipefail
export LC_ALL=C TZ=Asia/Shanghai
action=${1:-verify}
if test "$action" = returned; then cd verified_export; fi
mapfile -t roots <src/package_roots.txt
all_paths() {
    find "${roots[@]}" -type f ! -path logs/exact_physical_dual.log -print0 | sort -z
}
test -z "$(find "${roots[@]}" -type l -print -quit)"
if test "$action" = create; then
    test ! -e SHA256SUMS
    set -C
    all_paths | xargs -0 sha256sum > SHA256SUMS
fi
n=$(wc -l <SHA256SUMS)
test "$n" -gt 1000
cmp <(all_paths | tr '\0' '\n') <(cut -c67- SHA256SUMS)
sha256sum --quiet -c SHA256SUMS
if test "$action" = returned; then
    cmp ../SHA256SUMS SHA256SUMS
    test -z "$(find . -type l -print -quit)"
    test "$(find . -type f ! -path ./SHA256SUMS | wc -l)" -eq "$n"
    echo "PASS returned archive is exactly the listed payload plus the manifest."
fi
echo "PASS $action $n of $n entries, zero missing or changed."
echo "Manifest SHA-256"
sha256sum SHA256SUMS
echo "Key files from this package"
sha256sum RESULT.md PROJECTIVE.md AXES.md AFFINE.md PROGRESS.md SHUTDOWN.md checks/physical_coverage.tsv
echo "VERIFIED $(TZ=Asia/Shanghai date -Iseconds)"

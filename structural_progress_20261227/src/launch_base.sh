#!/bin/bash
set -euo pipefail
export RESULT_PREFIX="$PWD/data/base"
[[ -e logs/self_gen.log && -e logs/self_perm.log && -e logs/sparse_after.log ]]
grep -q 'actions=550 fails=0' logs/sparse_after.log
grep 'COMPLEX (2,3)' logs/self_gen.log
./guard.sh bin/search_gen 3
./guard.sh bin/search_gen 3 2 4 1 20 230 24044
./guard.sh bin/search_perm_sym 3
./guard.sh bin/search_perm_sym 3 1 4 0 1 40 2000 7101
./guard.sh bin/search_perm_sym 3 1 12 0 1 16 4000 7108
./guard.sh bin/search_perm_sym 3 1 14 0 0 14 3500 7114
./guard.sh bin/search_perm_sym 3 1 14 0 1 14 3500 7214
./guard.sh bin/search_perm_sym 3 1 16 0 1 10 3000 7109
./guard.sh bin/search_perm_sym 3 0 14 0 0 12 250 5511
./guard.sh bin/search_perm_sym 3 0 18 0 0  8 220 6211
echo "BASE FINISHED $(date -Iseconds)"

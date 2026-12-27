#!/bin/bash
set -euo pipefail
./guard.sh src/cc.sh src/check_sparse.c -o bin/before
./guard.sh bin/before > logs/sparse_before.log 2>&1 || test $? -eq 2
cat logs/sparse_before.log
grep -q 'fails=[1-9]' logs/sparse_before.log
./guard.sh src/cc.sh -DFNAME='"search_perm_sym.c"' src/check_sparse.c -o bin/after
./guard.sh bin/after 2>&1 | tee logs/sparse_after.log
./guard.sh src/cc.sh src/search_gen.c -o bin/search_gen
./guard.sh src/cc.sh src/search_perm_sym.c -o bin/search_perm_sym
./guard.sh bin/search_gen test 2>&1 | tee logs/self_gen.log
./guard.sh bin/search_perm_sym test 2>&1 | tee logs/self_perm.log

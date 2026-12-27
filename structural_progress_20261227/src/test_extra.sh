#!/bin/bash
set -euo pipefail
./guard.sh src/cc.sh src/check_gen.c -o bin/check_gen
./guard.sh bin/check_gen
sed 's/MBc\[i\]\[j\]\[b \* hB + e\] = s;/MBc[i][j][b * hB + e] = conj(s);/' src/search_gen.c > tmp/neg_gen.c
! cmp -s tmp/neg_gen.c src/search_gen.c
./guard.sh src/cc.sh -DNEGATIVE -DFNAME='"../tmp/neg_gen.c"' src/check_gen.c -o bin/negative_gen
if ./guard.sh bin/negative_gen; then exit 1; else test $? -eq 2; fi
echo 'Negative control MBc restored incorrectly -> rejected'
./guard.sh python3 src/full_space.py checks/random_gen_*.txt > logs/full_random.jsonl
echo 'Full randomized checks passed'

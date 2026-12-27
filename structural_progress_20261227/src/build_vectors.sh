#!/bin/bash
set -euo pipefail
# Deliberately faulty versions for two independent controls.
sed 's/MBc\[i\]\[j\]\[b \* hB + e\] = s;/MBc[i][j][b * hB + e] = conj(s);/' src/search_gen.c >tmp/wrong_conj.c
! cmp -s tmp/wrong_conj.c src/search_gen.c
for what in gen perm;do
    ./guard.sh src/cc.sh "src/vector_$what.c" -o "bin/vector_$what"
    ./guard.sh "bin/vector_$what" >"checks/vector_$what.hex"
    ./guard.sh python3 -u src/exact_vectors.py "checks/vector_$what.hex"
    if [[ "$what" == gen ]];then name=../tmp/wrong_conj.c;else name=../originals/search_perm_sym.c;fi
    ./guard.sh src/cc.sh "-DIMPL=\"$name\"" "src/vector_$what.c" -o "bin/vector_bad_$what"
    ./guard.sh "bin/vector_bad_$what" >"checks/vector_bad_$what.hex"
    ./guard.sh python3 -u src/exact_vectors.py "checks/vector_bad_$what.hex" negative
done
echo "VECTORS FINISHED $(TZ=Asia/Shanghai date -Iseconds)"


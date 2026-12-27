#!/bin/bash
set -eu
exec "$BASE/deps/ziglang/zig" cc -O3 -march=native -std=gnu11 -fno-math-errno -fno-signed-zeros -fcx-limited-range -pthread "$@" -lm

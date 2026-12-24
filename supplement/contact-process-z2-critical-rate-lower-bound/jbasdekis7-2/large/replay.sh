#!/usr/bin/env bash
# Run from a writable checkout with Python assertions enabled.
set -euo pipefail
cd "$(dirname "$0")"
build=$(mktemp -d)
printf 'Temporary directory for the checked files: %s\n' "$build"
cd rate3993
tail -1 witness.sha256 | sha256sum -c -
xz -dc b88.wit.xz >"$build/b88.wit"
head -1 witness.sha256 | (cd "$build" && sha256sum -c -)
cd ../expanded
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  -fsanitize=signed-integer-overflow -fno-sanitize-recover=signed-integer-overflow \
  large_audit.cpp -o "$build/checker"
python3 -BS small_check.py "$build/checker"
python3 -BS large_verify.py --checker "$build/checker" --snapshot "$build/b88.wit" --rate 3993/10000 2>&1 | tee "$build/replay.log"
grep -Fx 'Strictly negative upper sum verified' "$build/replay.log"
grep -Fx 'rate 3993/10000 mass 2089326931376733 charge 430731828 two singleton hits 421014952 upper -8474807981853286901' "$build/replay.log"
cd ..
python3 -IS ../pair375/independent.py
python3 -IS corollary.py "$build/replay.log" "$build/b88.wit" square.json

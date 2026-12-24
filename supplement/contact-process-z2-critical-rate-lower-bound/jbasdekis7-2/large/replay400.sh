#!/usr/bin/env bash
# Verify the large 2/5 calculation and its two-rate corollary.
set -euo pipefail
cd "$(dirname "$0")"
build=$(mktemp -d)
printf 'Temporary directory for the checked files: %s\n' "$build"
cd rate400
sha256sum -c parts.sha256
cat c92.part-00 c92.part-01 c92.part-02 c92.part-03 > "$build/c92.shuffled.xz"
tail -1 witness.sha256 | (cd "$build" && sha256sum -c -)
g++ -std=c++20 -O3 -Wall -Wextra -pedantic shuffle.cpp -o "$build/shuffle"
xz -dc "$build/c92.shuffled.xz" | "$build/shuffle" unpack > "$build/c92.wit"
head -1 witness.sha256 | (cd "$build" && sha256sum -c -)
cd ../expanded
g++ -std=c++20 -O3 -march=native -Wall -Wextra -DSORT_LIMIT=4194304 \
  -fsanitize=signed-integer-overflow -fno-sanitize-recover=signed-integer-overflow \
  large_audit.cpp -o "$build/checker"
python3 -BS small_check.py "$build/checker"
python3 -BS large_verify.py --checker "$build/checker" --snapshot "$build/c92.wit" --rate 2/5 2>&1 | tee "$build/replay.log"
grep -Fx 'Strictly negative upper sum verified' "$build/replay.log"
grep -Fx 'charge x8 215385082904 upper x8 -3666930564578281552' "$build/replay.log"
cd ..
python3 -IS ../pair375/independent.py
python3 -IS corollary.py "$build/replay.log" "$build/c92.wit" orc400.json.xz

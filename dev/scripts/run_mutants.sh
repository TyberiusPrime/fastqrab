#!/usr/bin/env bash
set -euo pipefail

status=0
CARGO_TARGET_DIR=target cargo mutants -j 5 \
  --test-workspace true \
  --workspace \
  --baseline skip  \
  --copy-target true \
  --profile dev \
  "$@" || status=$?

# cargo mutants exits with an error if mutants were missed: that is when there is something to filter.
if [ -f mutants.out/missed.txt ]; then
  python dev/scripts/filter_mutants.py >mutants.out/missed_filtered.txt
fi
exit "$status"

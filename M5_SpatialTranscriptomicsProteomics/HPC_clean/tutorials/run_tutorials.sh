#!/usr/bin/env bash
# Execute the six spatial tutorials in order, headless.
# Executed copies and logs go to $SPATIAL_OUT_DIR/tutorials_executed/.
set -uo pipefail
: "${SPATIAL_IN_DIR:?set SPATIAL_IN_DIR to the spatial_in folder}"
export SPATIAL_OUT_DIR="${SPATIAL_OUT_DIR:-results}"
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$SPATIAL_OUT_DIR/tutorials_executed"
mkdir -p "$OUT"
fail=0
for nb in "$HERE"/T0*.ipynb; do
  name="$(basename "$nb")"
  if jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=1800 \
       --output-dir "$OUT" "$nb" > "$OUT/${name%.ipynb}.log" 2>&1; then
    echo "OK     $name"
  else
    echo "FAILED $name (see $OUT/${name%.ipynb}.log)"
    fail=1
  fi
done
exit $fail

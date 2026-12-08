#!/bin/sh
# Run the Stata reference do-files in batch (from this folder): ./runall.sh [ch01 ch02 ...]
cd "$(dirname "$0")"
STATA=${STATA:-/Applications/Stata/StataMP.app/Contents/MacOS/stata-mp}
for c in ${@:-$(ls ch*.do | sed 's/\.do$//')}; do
  "$STATA" -b do "$c.do"
  if grep -q '^r([0-9]*);' "$c.log"; then echo "$c: error"; grep -B5 '^r([0-9]*);' "$c.log" | head -20; else echo "$c: ok"; fi
done

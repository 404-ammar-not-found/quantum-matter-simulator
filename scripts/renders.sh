#!/bin/bash
# Run sequentially: one dense cloud alone uses 1.6 GB of Metal memory.
set -euo pipefail
cd "$(dirname "$0")/.."
mode=${1:-all}
case "$mode" in
  all|verify|notes) ;;
  *) echo 'usage: bash scripts/renders.sh [all|verify|notes] [scene-stem ...]' >&2; exit 2 ;;
esac
if (($#)); then shift; fi
if (($#==0)); then
  set -- hydrogen_1s hydrogen_2p hydrogen_2s hydrogen_3d hydrogen_4f hydrogen_7i uranium_1s tritium helium
fi
scenes=()
for stem in "$@"; do
  [[ $stem =~ ^[a-z0-9_]+$ ]] || exit 2
  dense="scenes/$stem.json"
  large="scenes/${stem}_large_dots.json"
  for f in "$dense" "$large"; do
    [[ -f $f ]] || { echo "Missing $f" >&2; exit 2; }
  done
  if [[ $mode == all ]]; then
    build/solve "$dense"
    build/render "$dense"
    build/render "$large"
  elif [[ $mode == notes ]]; then
    build/render "$dense" --notes-only
    build/render "$large" --notes-only
  fi
  scenes+=("$dense" "$large")
done
xcrun swift -O -suppress-warnings scripts/verify.swift "${scenes[@]}"

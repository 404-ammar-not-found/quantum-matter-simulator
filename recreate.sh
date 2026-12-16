#!/bin/bash
# Rebuild the published calculations and all 20 films on Apple Silicon.
set -euo pipefail
cd "$(dirname "$0")"

usage() {
  echo 'Usage: ./recreate.sh [all|simulate|render|verify]'
  echo '  all       Build, test, solve, retrain, render and verify (default)'
  echo '  simulate  Build, test, run benchmarks and regenerate caches and weights'
  echo '  render    Use existing build/render and caches; replace films and notes'
  echo '  verify    Decode existing films and check their companion notes'
}
mode=${1:-all}
if (( $# > 1 )); then usage >&2; exit 2; fi
case "$mode" in
  all|simulate|render|verify) ;;
  -h|--help) usage; exit 0 ;;
  *) usage >&2; exit 2 ;;
esac
if [[ $(uname -s) != Darwin || $(uname -m) != arm64 ]]; then
  echo 'Run from a native Apple Silicon terminal on macOS.' >&2; exit 1
fi
need() { command -v "$1" >/dev/null || { echo "Missing $1. See docs/renders.md." >&2; exit 1; }; }
need xcrun
xcrun --find swift >/dev/null
movies=(scenes/*.json)
if (( ${#movies[@]} != 20 )); then echo 'Expected 20 scene files. Check scenes/.' >&2; exit 1; fi
stage=setup
trap 'echo "Failed during $stage (line $LINENO)." >&2' ERR

if [[ $mode == all || $mode == simulate ]]; then
  for tool in cmake ninja uv python3 curl; do need "$tool"; done
  stage='data verification'
  python3 datasets/fetch.py
  stage='MLX setup'
  py=build/water-env/bin/python
  if [[ ! -x $py ]]; then uv venv --python 3.12 build/water-env; fi
  uv pip install --python "$py" mlx==0.32.5 mlx-metal==0.32.5
  mlx_dir=$("$py" -c 'import sysconfig; print(sysconfig.get_path("purelib") + "/mlx/share/cmake/MLX")')
  stage='release build'
  cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
    -DTRAIN_WATER=ON -DMLX_DIR="$mlx_dir"
  cmake --build build
  stage='numerical and dataset tests'
  mkdir -p build/reproduction
  ctest --test-dir build -V | tee build/reproduction/tests.log
  stage='helium benchmark'
  build/helium 3 14 16 | tee build/reproduction/helium.log
  stage='molecular hydrogen benchmark'
  build/h2 | tee build/reproduction/h2.log
  stage='hydrogen pulse benchmark'
  build/pulse | tee build/reproduction/pulse.log
  stage='water training'
  build/train_water | tee build/reproduction/training.log
  stage='water validation'
  build/train_water --export-validation | tee build/reproduction/water.log
  for scene in "${movies[@]}"; do
    case "$scene" in scenes/water_*|*_large_dots.json) continue ;; esac
    stage="solve $scene"
    build/solve "$scene"
  done
  echo 'Simulation caches and benchmark logs regenerated.'
fi
if [[ $mode == all || $mode == render ]]; then
  # Render sequentially to limit peak unified memory use.
  for scene in "${movies[@]}"; do
    stage="render $scene"
    build/render "$scene"
  done
fi
if [[ $mode != simulate ]]; then
  stage='film verification'
  xcrun swift -O -suppress-warnings scripts/verify.swift "${movies[@]}"
  echo "Verified ${#movies[@]} films and their notes."
fi

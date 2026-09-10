#!/bin/sh
# Build and verify the whole collection at low CPU priority.
#
# Verifies source hashes and all five supplements, then builds the five
# papers in a temporary directory. --no-latex omits the paper builds;
# --quick omits the large upper-bound certificate replay.

set -eu
cd "$(dirname "$0")"

NICE="nice -n 10"
BUILD_LATEX=yes
UPPER_OPTION=
for option in "$@"; do
  case "$option" in
    --no-latex) BUILD_LATEX=no ;;
    --quick) UPPER_OPTION=--quick ;;
    *) echo "Unknown option: $option" >&2; exit 2 ;;
  esac
done

echo "== Repository environment layout"
test -f pyproject.toml
test -f uv.lock
NESTED_UV_FILES=$(find supplement -type f \
  \( -name pyproject.toml -o -name uv.lock \) -print)
if [ -n "$NESTED_UV_FILES" ]; then
  echo "Nested uv project files are not allowed; the root project owns all supplements:" >&2
  echo "$NESTED_UV_FILES" >&2
  exit 1
fi
NO_PROJECT_FLAG='--no-pro''ject'
if grep -R --line-number --fixed-strings \
    --exclude-dir=.venv --exclude-dir=__pycache__ -- "$NO_PROJECT_FLAG" \
    README.md verify.sh supplement; then
  echo "A documented uv command bypasses the repository's frozen environment" >&2
  exit 1
fi

echo "== Repository source manifest"
$NICE sha256sum -c SHA256SUMS

echo "== Release manifests"
for dir in supplement/robust-interpolation \
           supplement/all-horizon-dimension-gaps \
           supplement/scalar-schedules \
           supplement/joint-horizon-dimension \
           supplement/quadratic-huber; do
  echo "-- $dir"
  (cd "$dir" && $NICE sha256sum -c SHA256SUMS)
done

echo "== Robust-interpolation supplement"
$NICE uv run --frozen python \
  supplement/robust-interpolation/verify_robust_potential_gap.py
$NICE uv run --frozen python -m unittest \
  supplement/robust-interpolation/test_robust_potential_gap.py

echo "== All-horizon supplement"
$NICE uv run --frozen python \
  supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py
$NICE uv run --frozen python \
  supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py 1000000
$NICE uv run --frozen python -m unittest \
  supplement/all-horizon-dimension-gaps/test_all_horizon_gap.py

echo "== Scalar schedules supplement"
$NICE uv run --frozen python supplement/scalar-schedules/verify.py

echo "== Horizon-dimension supplement"
$NICE uv run --frozen python supplement/joint-horizon-dimension/verify.py $UPPER_OPTION

echo "== Quadratic-Huber constant"
$NICE uv run --frozen python supplement/quadratic-huber/verify.py

if [ "$BUILD_LATEX" = yes ]; then
  echo "== LaTeX builds"
  BUILD_DIR=$(mktemp -d)
  trap 'rm -rf "$BUILD_DIR"' EXIT
  for tex in notes/*/*.tex; do
    dir=$(dirname "$tex")
    base=$(basename "$tex")
    echo "-- $tex"
    (cd "$dir" && \
      for pass in 1 2 3; do
        $NICE pdflatex -interaction=nonstopmode -halt-on-error \
          -output-directory "$BUILD_DIR" "$base" > /dev/null
      done && \
      ! grep -q 'undefined' "$BUILD_DIR/${base%.tex}.log")
  done
fi

echo "All checks passed."

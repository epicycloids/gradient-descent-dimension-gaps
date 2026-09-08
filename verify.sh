#!/bin/sh
# Build and verify the whole collection at low CPU priority.
#
# Verifies the repository-wide source manifest and all five supplement
# release manifests, replays every exact verifier and focused test, and
# then builds all four papers with pdflatex into a disposable temporary
# directory, leaving no LaTeX build products in the note directories. Pass
# --no-latex to skip the LaTeX builds.
#
# Requirements: a Linux environment with GNU coreutils; uv; and a standard
# LaTeX installation for the builds. The root pyproject.toml and uv.lock own
# one frozen Python environment for every supplement.

set -eu
cd "$(dirname "$0")"

NICE="nice -n 10"
BUILD_LATEX=yes
[ "${1:-}" = "--no-latex" ] && BUILD_LATEX=no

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
for dir in supplement/dimension-gap \
           supplement/robust-interpolation \
           supplement/all-horizon-dimension-gaps \
           supplement/scalar-schedules \
           supplement/joint-horizon-dimension; do
  echo "-- $dir"
  (cd "$dir" && $NICE sha256sum -c SHA256SUMS)
done

echo "== Dimension-gap supplement"
$NICE uv run --frozen python \
  supplement/dimension-gap/compute/verify_path_certificate.py \
  supplement/dimension-gap/compute/path-cover.json
$NICE uv run --frozen python -m unittest discover \
  -s supplement/dimension-gap/compute -p 'test_*.py'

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
$NICE uv run --frozen python supplement/joint-horizon-dimension/verify.py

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

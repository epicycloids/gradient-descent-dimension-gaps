# Exact checker for the robust three-step constructions

This directory contains a dependency-free rational checker for the two
certified theorems of
[Three-step dimension gaps for gradient descent](../../notes/three-step-dimension-gaps/three-step-dimension-gaps.tex),
which share one three-step planar geometry:

- the pointwise theorem: the exact radius-\(1/59\) static interpolation
  potential with terminal target \(C=47267401/737500000\), the direct-edge
  obstruction beyond that radius, and the scalar-transfer caps giving the
  displayed bound \(S=15507969961/242347220000\) and the exact positive
  gap \(C-S\); and
- the common-adversary theorem: the single explicit convex \(1\)-smooth
  function, with center terminal value \(L=828889/12500000\), that
  witnesses a dimension gap throughout the radius-\(3/196\) schedule cube.

The checker enumerates all \(20\times8=160\) directed edge/vertex slacks on
the radius-\(1/59\) cube, all 84 simple directed cycles, and all 16 simple
paths from the stationary node to the terminal node. It also verifies the
center interpolation data, displayed center locations, and branch identities
defining the explicit conjugate interpolant, together with the exact step
regimes and rational stability bounds used on the radius-\(3/196\) cube.

The repository-level `pyproject.toml` and `uv.lock` govern this checker and all
other Python entry points in the collection. From the repository root, run:

```console
uv run --frozen python \
  supplement/robust-interpolation/verify_robust_potential_gap.py
uv run --frozen python -m unittest \
  supplement/robust-interpolation/test_robust_potential_gap.py
```

To verify the paper and the supplement bytes recorded with this release,
run `sha256sum -c SHA256SUMS` from this directory.

The script verifies finite rational identities and inequalities. The
smooth-convex interpolation theorem, shortest-path characterization,
cocoercivity argument, and interpretation of the scalar certificate are the
mathematical parts proved or cited in the paper. The full scalar box-cover
certificate is recorded in
[`../dimension-gap`](../dimension-gap/README.md). The program uses explicit
validation rather than Python assertions and rejects optimized execution, so
its checks cannot be disabled with `python -O`.

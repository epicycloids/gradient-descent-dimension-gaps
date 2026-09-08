# Exact checker for the robust three-step constructions

This checker verifies the rational arithmetic for the two dimension-gap
theorems in
[Three-step dimension gaps for gradient descent](../../notes/three-step-dimension-gaps/three-step-dimension-gaps.tex).
Both constructions use the same planar interpolation data at the schedule
$a=(9/5,249/100,123/100)$. Schedule cubes are centered at $a$, with
radius measured in the maximum norm.

- For each schedule in the radius-$1/59$ cube, the theorem “Pointwise
  gap; exact radius” constructs a planar interpolating function using fixed
  function values, with terminal target $C=47267401/737500000$.
  The checker verifies these values, the obstruction on the direct
  interpolation edge beyond that radius, and the bounds that transfer the
  scalar certificate across the cube. The scalar upper bound is
  $S=15507969961/242347220000$, with exact positive gap $C-S$.
- The theorem “A common adversary on a schedule cube” gives one explicit
  convex function with a $1$-Lipschitz gradient that witnesses a dimension
  gap throughout the radius-$3/196$ cube. Its terminal value at the center
  schedule is $L=828889/12500000$.

The checker evaluates the slacks of all 20 directed interpolation edges at
the 8 vertices of the radius-$1/59$ cube, for a total of
$20\times8=160$ checks. It enumerates all 84 simple directed cycles and
all 16 simple paths from the stationary node to the terminal node. It also
verifies the interpolation data and iterate locations at the center schedule,
the piecewise formulas defining the function by convex conjugation, and the
step-size ranges and rational stability bounds used on the
radius-$3/196$ cube.

The checker uses only the Python standard library. The root
[pyproject.toml](../../pyproject.toml) and [uv.lock](../../uv.lock) specify the
shared environment for the collection. From the collection root, run:

```console
uv run --frozen python \
  supplement/robust-interpolation/verify_robust_potential_gap.py
uv run --frozen python -m unittest \
  supplement/robust-interpolation/test_robust_potential_gap.py
```

To check the paper and supplement files against the release checksums, run
`sha256sum -c SHA256SUMS` from this directory.

The paper proves or cites the smooth-convex interpolation theorem,
shortest-path characterization, cocoercivity argument, and interpretation of
the scalar certificate. The full
[scalar covering certificate](../dimension-gap/README.md) is in the
dimension-gap supplement. The program uses explicit validation and rejects
`python -O`.

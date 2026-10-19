# Scalar schedules

This supplement verifies the exact three-step scalar evaluations in [Three-step dimension gaps for gradient descent](../../notes/three-step-dimension-gaps/three-step-dimension-gaps.tex) and the short-horizon sign-equivalence bounds in [Predetermined gradient descent: horizon, dimension, and step signs](../../notes/horizon-dimension-bounds/horizon-dimension-bounds.tex).

From the repository root, run:

```sh
uv run --frozen python supplement/scalar-schedules/verify.py
```

The verification suite performs two sets of exact rational checks:

1. **Exact three-step scalar evaluations (`arithmetic/scalar_order_oracle.py` and `arithmetic/verify_scalar_order_oracle.py`):** For each of the two rational three-step schedules below, the program enumerates all $`60`$ spatial orderings $`\pi`$ and all $`9{,}780`$ candidate facial stationarity systems, discards singular systems, solves the nonsingular systems in exact rational arithmetic, retains feasible gradient vectors, and reconstructs maximizing piecewise-quadratic functions:

| Schedule $`h`$ | Exact scalar worst case $`W_{3,1}(h)`$ |
|---|---|
| $`(9/5,\ 249/100,\ 123/100)`$ | $`25/602`$ |
| $`(1.8353756,\ 2.5119018,\ 1.2271572)`$ | $`1250000/30372173`$ |

   The first schedule is the center schedule $`a`$ used in the three-step and all-horizon dimension-gap papers; the second is an additional benchmark schedule (with exact decimal entries) giving $`V^+_{3,1}\le1250000/30372173`$.

2. **Sign equivalence through five steps (`arithmetic/verify_four_step_sign_equivalence.py` and `arithmetic/verify_five_step_sign_equivalence.py`):** Verifies the rational inequalities in the symbolic proof that $`W_{3,1}(h)\gt 1/28`$ for all $`h\in[0,\infty)^3`$, replays the $`21`$-box interval covering tree in [four-step-cover.json](certificates/four-step-cover.json) (with outward-rounded $`10^{-6}`$ grid endpoints) to certify $`W_{4,1}(h)\gt 1/41`$ for all $`h\in[0,\infty)^4`$, and checks the radical inequalities showing that the composed positive schedules for $`N=3,4,5`$ satisfy $`V^+_{3,d}\lt 9/200`$, $`V^+_{4,d}\lt 1/32\lt 1/28`$, and $`V^+_{5,d}\lt 5/206\lt 1/41`$.

The enumeration enforces a hard cap of $`10{,}000`$ linear systems per schedule and $`1{,}000`$ boxes in the covering tree, and requires Python assertions to be enabled. From this directory, `sha256sum -c SHA256SUMS` checks the supplement manifest.

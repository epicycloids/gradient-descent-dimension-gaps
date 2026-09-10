# Scalar schedules

This supplement verifies the exact evaluations in [Three-step dimension gaps](../../notes/three-step-dimension-gaps/three-step-dimension-gaps.tex) and the short-horizon sign comparisons in [Predetermined gradient descent](../../notes/horizon-dimension-bounds/horizon-dimension-bounds.tex).

From the collection root, run:

```sh
uv run --frozen python supplement/scalar-schedules/verify.py
```

The program uses rational arithmetic to enumerate all 9,780 candidate linear systems for each schedule:

| Schedule | Exact scalar worst case |
|---|---|
| $(9/5,249/100,123/100)$ | $25/602$ |
| $(1.8353756,2.5119018,1.2271572)$ | $1250000/30372173$ |

The decimal entries in the second row are exact. The program reconstructs maximizing piecewise quadratic functions, checks their interpolation inequalities, and verifies cases with known analytic values. The proof that the enumeration contains a global maximizer is in the three-step paper.

The remaining checks verify the rational inequalities in the three-step lower-bound proof and a complete cover by 21 boxes for the nonnegative four-step scalar lower bound. The latter uses [four-step-cover.json](certificates/four-step-cover.json). Endpoints are rounded outward to multiples of $10^{-6}$, so every real point in the initial box is covered. The paper combines these lower bounds with explicit positive schedules and its deletion argument to prove sign equivalence through five steps.

The enumeration permits at most 10,000 systems per schedule and the covering calculation at most 1,000 boxes. Exceeding either limit raises an error. Run with Python assertions enabled. [SHA256SUMS](SHA256SUMS) records the supplement files.

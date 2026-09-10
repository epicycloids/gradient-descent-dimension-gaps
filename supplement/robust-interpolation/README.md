# Three-step interpolation and perturbation bounds

This supplement checks the rational calculations in [Three-step dimension gaps for gradient descent](../../notes/three-step-dimension-gaps/three-step-dimension-gaps.tex). Both constructions use the center schedule $a=(9/5,249/100,123/100)$ and the same planar starting point and gradients. The sampled function values differ.

- On the cube $\|h-a\|_\infty\le1/59$, the fixed sample values interpolate for every schedule. Their terminal value is $C=47267401/737500000$, above the scalar upper bound $S=15507969961/242347220000$. The direct interpolation inequality from the minimizer to the terminal point rules out a larger radius for these gradients and this terminal target.
- On the cube $\|h-a\|_\infty\le3/196$, one explicit function has terminal value above every scalar instance. Its center value is $L=828889/12500000$.

The program checks all 20 directed interpolation inequalities at each of the eight vertices of the larger cube. It also checks the 20 center inequalities, the quadratic branches defining the conjugate construction, the gradient norm bounds, and the rational trajectory and objective estimates. Additional graph checks enumerate the 84 simple directed cycles and the 16 simple paths from the minimizer to the terminal point.

From the collection root, run:

```console
uv run --frozen python \
  supplement/robust-interpolation/verify_robust_potential_gap.py
uv run --frozen python -m unittest \
  supplement/robust-interpolation/test_robust_potential_gap.py
```

The checker uses the Python standard library and rejects `python -O`. The shared environment is specified by the root [pyproject.toml](../../pyproject.toml) and [uv.lock](../../uv.lock). From this supplement directory, `sha256sum -c SHA256SUMS` checks the release files.

The paper proves the interpolation and stability arguments. The [scalar supplement](../scalar-schedules/README.md) computes the exact center value $W_1(a)=25/602$ used in the scalar perturbation estimate.

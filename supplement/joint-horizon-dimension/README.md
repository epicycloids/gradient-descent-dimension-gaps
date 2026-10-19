# Joint horizon–dimension bounds

This supplement certifies the finite numerical and combinatorial inequalities used in [Predetermined gradient descent: horizon, dimension, and step signs](../../notes/horizon-dimension-bounds/horizon-dimension-bounds.tex). The paper proves the smooth-convex realizations, subset-selection arguments, and leaf-doubling reductions; the programs here verify the finite interval and integer bounds to which those arguments reduce:

- **Real-schedule lower-bound constants:** Using $`256`$-bit directed ball arithmetic (`python-flint`) and exact rational arithmetic, the verifier checks the scalar growth and one-step deletion inequalities for the real-step recursion and encloses the integral equation and derivative that determine the full-dimensional exponent $`1.5570593\lt p_\dagger\lt 1.5570595`$, the prefactor $`\gt 1/16`$, the superlogarithmic dimension slope $`a_\dagger\lt 8/9`$, and the sublogarithmic dimension gain $`90207/1880000`$.
- **Composed positive upper bounds:** Using exact integer and rational arithmetic, the verifier reconstructs the selected composition trees from [upper-splits.json.gz](certificates/upper-splits.json.gz) across leaf counts $`1\le m\le4{,}194{,}303`$, checking $`8{,}388{,}604`$ joins and $`2{,}097{,}152`$ dyadic seed inequalities to certify $`V^+_{N,d}\le0.211556239176(N+1)^{-s}`$ for all $`N\ge2^{21}-1`$. It also verifies [small-upper-trees.json](certificates/small-upper-trees.json) for the all-horizon bound $`V^+_{N,d}\le\frac{1+\sqrt2}{8}(N+1)^{-s}`$.

From the repository root, run:

```sh
uv run --frozen python supplement/joint-horizon-dimension/verify.py
```

To run the real-schedule checks, the small-tree upper-bound checks, and the SHA-256 check on `upper-splits.json.gz` without replaying the $`8{,}388{,}604`$ large-tree joins, pass `--quick`:

```sh
uv run --frozen python supplement/joint-horizon-dimension/verify.py --quick
```

All scripts require Python assertions to be enabled. The root [pyproject.toml](../../pyproject.toml) and [uv.lock](../../uv.lock) pin `python-flint`, and [SHA256SUMS](SHA256SUMS) records the supplement manifest.

# Joint horizon–dimension bounds

This supplement accompanies [Predetermined gradient descent: horizon, dimension, and step signs](../../notes/horizon-dimension-bounds/horizon-dimension-bounds.tex).

From the collection root, run:

```sh
uv run --frozen python supplement/joint-horizon-dimension/verify.py
```

The real-step calculation uses directed interval arithmetic to verify the scalar inequalities in the proof: polynomial growth bounds, the deletion inequalities, the integral signs defining the critical exponent, its slope, and the weighted inequalities in the dimension bound. The certified exponent for dimension $N+1$ is $1.5570595$; the sublogarithmic dimension gain is $90207/1880000$.

The upper-bound calculation uses integer arithmetic. It reconstructs the selected composition trees from [upper-splits.json.gz](certificates/upper-splits.json.gz), checks 8,388,604 joins, and verifies 2,097,152 seed inequalities. The paper proves how leaf replacement and unit-step padding extend these finite comparisons to every $N\ge2097151$. The joining steps use exact tree parameters; the integer quantities are one-sided bounds used for verification.

To run the smaller checks and verify the archive hash without reconstructing the large certificate, use:

```sh
uv run --frozen python supplement/joint-horizon-dimension/verify.py --quick
```

Quick mode omits the large upper-bound comparisons. The separate [small tree certificate](certificates/small-upper-trees.json) supplies the finite comparisons for the all-horizon upper bound with constant $(1+\sqrt2)/8$.

The paper supplies the smooth convex realizations, subset-selection arguments, and dimension estimates. The programs certify the finite arithmetic used in those proofs. Run with assertions enabled. The root environment fixes python-flint for directed interval arithmetic, and [SHA256SUMS](SHA256SUMS) records the supplement files.

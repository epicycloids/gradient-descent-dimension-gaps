# Horizon–dimension bounds: verification supplement

This supplement verifies finite calculations used in [Gradient descent with predetermined steps: dimension, sign, and worst-case bounds](../../notes/horizon-dimension-bounds/horizon-dimension-bounds.tex).

From the collection root, run:

~~~sh
uv run --frozen python supplement/joint-horizon-dimension/verify.py
~~~

The root [pyproject.toml](../../pyproject.toml) and [uv.lock](../../uv.lock) specify python-flint 0.9.0 for Arb interval arithmetic. The other computations use the Python standard library. Run Python with assertions enabled.

## Computations

The paper's subsection “The normalized sequence estimate” defines $J(\alpha,\lambda)$, which controls the exponential factor in Ye–Liu's product bound. The parameter $\alpha$ specifies the weight $W_\alpha(t)=\alpha t^{-1-\alpha}$, and $\lambda$ is the coefficient of a linear penalty in the pointwise maximization that defines the integrand. The program [certify_signed_sequence_slack.py](arithmetic/certify_signed_sequence_slack.py) separately checks two bounds. Both calculations use $\lambda=0.4506$, exact decimal parameters, and 128-bit Arb arithmetic:

| $\alpha$ | Equal subintervals of $[0,1/2]$ | Certified inequality |
|---|---:|---|
| $0.6342$ | 512 | $J(0.6342,0.4506)<-1/20000$ |
| $0.634161$ | 2,048 | $J(0.634161,0.4506)<-1/2500000$ |

The first calculation reproduces Ye–Liu's Appendix B certificate. The second certifies a rational parameter closer to their reported numerical threshold. The returned interval encloses a computed upper bound for $J$ and may lie entirely above $J$. Floating-point calculations choose positive tangent points; the analytic tangent inequality is valid at every such point. The paper proves the tangent and quadrature inequalities used in the calculation.

The program also verifies:

- Lower bounds on the reciprocal rate parameters $z$ of 1,020 saved composition trees with at most 511 leaves. In the paper's appendix “The constructive upper comparison,” the F-type trees give terminal objective bounds $1/(2z)$, and the S-type trees supply inputs to further compositions. The code [certify_upper_constants.py](arithmetic/certify_upper_constants.py) checks the saved parameter bounds from Grimmer–Shu–Wang's composition rules, the integer comparisons for the upper-bound constants, and rejection of a deliberately incorrect bound.
- Eighty rational sample checks of the linear and cubic coefficient identities from odd Lagrange interpolation, and the resulting bounds from quadratic and Huber functions, including the exact one-step case. See the appendix “A sharper common scalar lower bound” and [verify_coefficient_huber_floor.py](arithmetic/verify_coefficient_huber_floor.py).
- Ma–Chen and Jung–Cho–Yun examples: agreement between dynamic programming and direct enumeration, projection and interpolation inequalities, and the terminal-value identity for real steps. The checks are in [verify_dimension_chain.py](arithmetic/verify_dimension_chain.py) and [verify_checkpoint_chain.py](arithmetic/verify_checkpoint_chain.py). The latter also runs a floating-point diagnostic of the inequality in the paper's lemma “Checkpoint selection with fixed gaps.”

## Mathematical inputs

The general dimension bounds use the spectral estimates, weighted selection argument, and restriction to consecutive checkpoints proved in the paper. They also use the cited hard-instance constructions and sequence theorems of Ma–Chen, Jung–Cho–Yun, and Ye–Liu. The finite checks test implementations of those constructions on particular examples.

In “Parameters for the sequence estimate,” the paper proves $J(4/5,1/2)<-3/28$ analytically. The asymptotic scalar coefficient bound also has an analytic proof, using trigonometric identities; its finite rational checks are listed above. The paper gives full references for the inequalities and composition rules.

The mathematical programs are in [arithmetic/](arithmetic/). The file [certificates/upper-trees.json](certificates/upper-trees.json) records the selected trees and integer rate bounds; routine verification replays those saved trees. [SHA256SUMS](SHA256SUMS) records the files in this supplement, which are also covered by the [root manifest](../../SHA256SUMS).

# Scalar schedules: verification supplement

This supplement verifies the scalar calculations in [Gradient descent with predetermined steps: dimension, sign, and worst-case bounds](../../notes/horizon-dimension-bounds/horizon-dimension-bounds.tex).

From the collection root, run:

~~~sh
uv run --frozen python supplement/scalar-schedules/verify.py
~~~

The program uses integer and rational arithmetic. It enumerates all 9,780 linear systems for each of two three-step schedules:

| Schedule | Exact worst-case value |
|---|---|
| $(9/5,249/100,123/100)$ | $25/602$ |
| $(1.8353756,2.5119018,1.2271572)$ | $1250000/30372173$ |

The second schedule's decimal entries are exact. The program also verifies:

- The reconstructed piecewise quadratic worst-case functions, test cases with known exact values, interpolation inequalities, and agreement with the earlier scalar path model. These checks are in [verify_scalar_order_oracle.py](arithmetic/verify_scalar_order_oracle.py).
- The rational inequalities in the three-step lower-bound proof.
- The complete 21-box cover in the four-step lower-bound proof, including agreement with the saved certificate.

The enumeration allows at most 10,000 systems per schedule; the covering procedure allows at most 1,000 boxes. The program exits unsuccessfully if either limit prevents completion. These limits are sufficient for the stated computations. The sign-deletion theorem is proved directly in the paper.

The mathematical programs are in [arithmetic/](arithmetic/). The entry point [verify.py](verify.py) loads the earlier polynomial model from [reference/path_cover.py](reference/path_cover.py) for comparison, without rerunning its subdivision search.

The file [certificates/four-step-cover.json](certificates/four-step-cover.json) contains the full covering tree and its rational inputs. Box endpoints are rounded outward to multiples of $10^{-6}$, ensuring coverage of every real-valued point of the initial nonnegative four-step box. The paper's inequalities reduce any counterexample to that box and justify reducing or rejecting its subboxes.

[SHA256SUMS](SHA256SUMS) records the files in this supplement. The collection's [root manifest](../../SHA256SUMS) also covers the manuscript, environment files, and verification commands. Run Python with assertions enabled.

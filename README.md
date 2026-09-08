# Gradient-descent dimension bounds

This collection studies the worst terminal objective gap of gradient descent on smooth convex functions, with a bounded initial distance to a minimizer. Step sizes are chosen before the run and may depend on the number of steps $N$ and the dimension $d$. We consider both nonnegative and arbitrary real step sizes.

## Main paper

[Gradient descent with predetermined steps: dimension, sign, and worst-case bounds](notes/horizon-dimension-bounds/horizon-dimension-bounds.tex), the September 2026 review draft, gives bounds in terms of horizon and dimension, together with results in dimension one:

- For nonnegative schedules, a lower bound of order $N^{-\log_2(1+\sqrt3)}$ holds in $O(\log^2 N)$ dimensions.
- For real schedules, a lower bound of order $N^{-1.634161}$ holds in $O(\log N)$ dimensions. The paper gives explicit finite inequalities and dimension constants; analytic estimates also give lower bounds with weaker exponents.
- Both schedule classes admit upper bounds of order $N^{-\log_2(1+\sqrt2)}$, obtained from existing composition theorems.
- Negative steps cannot improve the scalar minimax value at any horizon. Real and nonnegative schedules also have the same minimax value through five steps in every dimension.
- In dimension one, schedules with rational step sizes have rational worst-case values, obtainable by finite exact enumeration. Two three-step values are evaluated exactly.

The paper builds on the lower bounds of Ma–Chen, Ye–Liu, and Jung–Cho–Yun, the upper constructions of Altschuler–Parrilo, Grimmer–Shu–Wang, and Zhang–Jiang, and the performance-estimation and interpolation framework. The optimal joint dependence on horizon and dimension remains open, as does the general question of whether negative steps improve the minimax value.

## Earlier papers

The [stable release](https://github.com/epicycloids/gradient-descent-dimension-gaps/releases/tag/v0.1.0) contains these three papers:

| Paper | Result |
|---|---|
| [Three-step dimension gaps](notes/three-step-dimension-gaps/three-step-dimension-gaps.tex) | Strict scalar–planar worst-case gaps throughout explicit neighborhoods of a three-step schedule. |
| [Dimension gaps at every horizon](notes/all-horizon-dimension-gaps/all-horizon-dimension-gaps.tex) | Strict scalar–planar gaps at every horizon from three onward, and at every prefix of length at least three of one infinite positive schedule. |
| [The terminal dimension ceiling](notes/terminal-dimension-ceiling/terminal-dimension-ceiling.tex) | For a fixed real $N$-step schedule, the worst-case value is constant in dimension once $d\geq N+1$. |

The [scalar supplement](supplement/scalar-schedules/README.md) also determines the exact worst-case value at the three-step schedule $(9/5,249/100,123/100)$ used in the dimension-gap papers: $25/602$.

## Verification

From the collection root, run:

```sh
./verify.sh
```

The command checks file integrity, runs the five supplements, and builds all four papers. Use `--no-latex` to omit the builds. Verification needs Python 3.11 or newer, uv, and a standard LaTeX installation; it requires no optimization solver. The root [pyproject.toml](pyproject.toml) and [uv.lock](uv.lock) fix the Python dependencies, including python-flint 0.9.0 for interval arithmetic.

| Supplement | Computations |
|---|---|
| [Scalar schedules](supplement/scalar-schedules/README.md) | Exact three-step values and the four-step covering certificate. |
| [Joint bounds](supplement/joint-horizon-dimension/README.md) | Integral inequalities, composition-tree bounds, coefficient identities, and checks of adversarial examples. |
| [Dimension gap](supplement/dimension-gap/README.md) | The earlier scalar upper-bound certificate. |
| [Robust interpolation](supplement/robust-interpolation/README.md) | Interpolation inequalities throughout schedule neighborhoods. |
| [All horizons](supplement/all-horizon-dimension-gaps/README.md) | The extension of the dimension gap to arbitrary horizons. |

To build one manuscript, run pdflatex three times in its note directory, or use Tectonic. Tagged public releases include PDFs. The manuscripts and explanatory text use CC BY 4.0; software and machine-readable certificates use the MIT License. See [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff).

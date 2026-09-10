# Gradient-descent dimension bounds

This collection studies the worst terminal objective gap of gradient descent on convex functions with a $1$-Lipschitz gradient, starting within distance one of a minimizer. For a prescribed $N$-step schedule $h$, let $W_{N,d}(h)$ denote the worst case in dimension $d$. Minimizing over nonnegative schedules gives $V^+_{N,d}$; minimizing over arbitrary real schedules gives $V^{\mathbb R}_{N,d}$. Schedules may depend on $N$ and $d$.

## Horizon, dimension, and step signs

[Predetermined gradient descent: horizon, dimension, and step signs](notes/horizon-dimension-bounds/horizon-dimension-bounds.tex) gives the joint bounds. With unit smoothness and initial radius, set $s=\log_2(1+\sqrt2)$ and $\ell=\log N$.

- For sufficiently large $N$ and $d\ge C_d\ell$, the nonnegative-step bound is $V^+_{N,d}\ge cN^{-s}\ell^{-\kappa_0}\exp[-a_+\ell^2/d-C\ell^3/d^2]$, where $\kappa_0=0.4099765758\ldots$ and $a_+=0.3456032876\ldots$. Together with the upper bound below, this gives $V^+_{N,d}=N^{-s+o(1)}$ when $d/\log N\to\infty$.
- For arbitrary real steps, $V^{\mathbb R}_{N,N+1}\ge[16(N+1)^{1.5570595}]^{-1}$ for every $N\ge1$. The paper gives the corresponding joint dimension bound and exponent curves when $d$ is comparable to or smaller than $\log N$.
- Positive schedules give $V^+_{N,d}\le0.211556239176(N+1)^{-s}$ for every $d$ and $N\ge2097151$.
- Negative steps cannot improve the scalar minimax value at any horizon. In every dimension, the two sign domains also have the same minimax value through five steps.

The unrestricted nonnegative polynomial exponent is due to [Ye–Liu](https://arxiv.org/abs/2609.09152v1). The paper quantifies the logarithmic loss and dimension dependence. [Grimmer–Shu–Wang](https://arxiv.org/abs/2410.16249v2) give the upper coefficient $0.21156$ for $N\ge2^{18}-1$. Concurrent work of [Zhang–Jiang](https://arxiv.org/abs/2410.12395v2) obtains the same optimized schedules by concatenation. Using Grimmer–Shu–Wang’s composition family, the present paper certifies the slightly smaller coefficient $0.211556239176$ for $N\ge2^{21}-1$.

## The quadratic–Huber constant

[An elliptic constant in lower bounds for gradient descent](notes/quadratic-huber-constant/quadratic-huber-constant.tex) solves the asymptotic optimization of the lower bound supplied by scalar quadratics and an affine-trajectory Huber test. Its constant satisfies

$$
0.304194775980<C_{\rm QH}<0.304194775981.
$$

The paper gives an exact characterization by complete elliptic integrals, the unique finite optimizing polynomials, and their scaled limit. For the full gradient-descent problem, it yields

$$
V^{\mathbb R}_{N,d}\ge\frac{c}{(N+1/2)^2+4c/3},\qquad c=0.304194775980,
$$

for both sign domains, every $N\ge1$, and every $d\ge1$. The exact constant belongs to the stated test bound; the full scalar minimax value remains open.

## Dimension dependence for prescribed schedules

| Paper | Result |
|---|---|
| [Three-step dimension gaps](notes/three-step-dimension-gaps/three-step-dimension-gaps.tex) | Strict scalar–planar worst-case gaps throughout explicit schedule neighborhoods; exact scalar evaluation by finite rational enumeration. |
| [Dimension gaps at every horizon](notes/all-horizon-dimension-gaps/all-horizon-dimension-gaps.tex) | Strict scalar–planar gaps at every horizon from three onward, and at every prefix of length at least three of one infinite positive schedule. |
| [The terminal dimension bound](notes/terminal-dimension-ceiling/terminal-dimension-ceiling.tex) | For a fixed real $N$-step schedule, the worst-case value is constant once $d\ge N+1$. |

At the three-step schedule $(9/5,249/100,123/100)$ used in the dimension-gap constructions, the exact scalar worst-case value is $25/602$.

## Verification

From the collection root, run:

```sh
./verify.sh
```

The command checks file integrity, runs the five supplements, and builds the five papers. Use `--no-latex` to omit the builds. `--quick` skips reconstruction of the large upper-bound certificate while still checking its file hash; it does not verify those large-tree inequalities. The full upper check processes 8,388,604 selected joins and 2,097,152 seed comparisons.

| Supplement | Computations |
|---|---|
| [Joint bounds](supplement/joint-horizon-dimension/README.md) | Directed interval bounds for the real-step constants and exact composition-tree certificates. |
| [Quadratic–Huber constant](supplement/quadratic-huber/README.md) | Rational series enclosures for the elliptic equation and its constant. |
| [Scalar schedules](supplement/scalar-schedules/README.md) | Exact three-step values and the finite inequalities used for sign equivalence through five steps. |
| [Robust interpolation](supplement/robust-interpolation/README.md) | Interpolation inequalities and perturbation bounds throughout the schedule neighborhoods. |
| [All horizons](supplement/all-horizon-dimension-gaps/README.md) | Rational checks for the extension to arbitrary horizons. |

Verification requires Python 3.11 or newer and uv. The root [pyproject.toml](pyproject.toml) and [uv.lock](uv.lock) fix the dependencies; no optimization solver is required. Building the papers also requires LaTeX or Tectonic. The [Papers workflow](https://github.com/epicycloids/gradient-descent-dimension-gaps/actions/workflows/papers.yml) builds PDFs from the current sources.

The papers and explanatory text use CC BY 4.0; software and machine-readable certificates use the MIT License. See [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff).

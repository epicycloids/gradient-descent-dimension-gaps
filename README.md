# Gradient-descent dimension bounds

This collection studies the worst-case terminal objective gap of gradient descent on differentiable convex functions $`f:\mathbb R^d\to\mathbb R`$ with $`1`$-Lipschitz gradient, starting within unit Euclidean distance of a minimizer $`x_\star`$. For a prescribed $`N`$-step schedule $`h=(h_1,\ldots,h_N)\in\mathbb R^N`$, write

```math
\begin{aligned}
x_{k+1}&=x_k-h_{k+1}\nabla f(x_k)\quad(0\le k\lt N),\\
W_{N,d}(h)&=\sup_{f,x_0,x_\star}\bigl(f(x_N)-f(x_\star)\bigr).
\end{aligned}
```

Minimizing $`W_{N,d}(h)`$ over nonnegative schedules $`h\in[0,\infty)^N`$ defines $`V^+_{N,d}`$, and minimizing over arbitrary real schedules $`h\in\mathbb R^N`$ defines $`V^{\mathbb R}_{N,d}`$, where the schedule may depend on both $`N`$ and $`d`$. For general smoothness $`L\gt 0`$ and initial distance $`R\gt 0`$, the rescaled objective $`(f(x_\star+Rz)-f(x_\star))/(LR^2)`$ and schedule $`Lh`$ reduce to $`L=R=1`$; multiplying unit-normalized objective bounds by $`LR^2`$ and dividing step sizes by $`L`$ restores the original units.

## Navigation

| Paper | Topic |
|---|---|
| [Predetermined gradient descent: horizon, dimension, and step signs](notes/horizon-dimension-bounds/horizon-dimension-bounds.tex) | Joint horizon–dimension lower bounds for $`V^+_{N,d}`$ and $`V^{\mathbb R}_{N,d}`$, composed positive upper bounds, and step-sign equivalence. |
| [An elliptic constant in lower bounds for gradient descent](notes/quadratic-huber-constant/quadratic-huber-constant.tex) | Exact asymptotic minimum $`C_{\rm QH}`$ of the scalar quadratic–Huber lower-bound envelope and its elliptic-integral characterization. |
| [Three-step dimension gaps for gradient descent](notes/three-step-dimension-gaps/three-step-dimension-gaps.tex) | Strict separation $`W_{3,1}(h)\lt W_{3,2}(h)`$ on explicit schedule cubes and exact scalar evaluation via spatial orderings. |
| [Dimension gaps for positive gradient-descent schedules from horizon three onward](notes/all-horizon-dimension-gaps/all-horizon-dimension-gaps.tex) | Extension of strict planar–scalar gaps to cubes of positive schedules at every horizon $`M\ge3`$ and to all prefixes of one infinite positive schedule. |
| [An $`(N+1)`$-dimensional bound for the terminal objective of gradient descent](notes/terminal-dimension-ceiling/terminal-dimension-ceiling.tex) | Stabilization of the fixed-schedule worst case $`W_{N,d}(h)=W_{N,\min\{d,N+1\}}(h)`$ at dimension $`d=N+1`$. |

### Horizon, dimension, and step signs

Let $`s=\log_2(1+\sqrt2)\approx1.2715533032`$ denote the silver exponent and write $`L=\log N`$. [Predetermined gradient descent: horizon, dimension, and step signs](notes/horizon-dimension-bounds/horizon-dimension-bounds.tex) proves:

- **Nonnegative schedules:** With $`D=2\sqrt2(1+\sqrt2)\log2`$, $`\kappa_0=\pi^2/(4Ds)\approx0.4099765758`$, and $`a_+=(s+2)/(2D)\approx0.3456032876`$,

```math
\begin{aligned}
V^+_{N,N+1}&\ge cN^{-s}[\log(N+2)]^{-\kappa_0}\quad(N\ge1),\\
V^+_{N,d}&\ge cN^{-s}L^{-\kappa_0}\exp\left(-a_+\frac{L^2}{d}-C\frac{L^3}{d^2}\right)\quad(N\ge N_0,\ d\ge C_dL).
\end{aligned}
```

  Combined with the constructive upper bound below, this gives $`V^+_{N,d}=N^{-s+o(1)}`$ whenever $`d/\log N\to\infty`$.
- **Arbitrary real schedules:** In full dimension $`d=N+1`$,

```math
V^{\mathbb R}_{N,N+1}\ge\frac1{16(N+1)^{1.5570595}}\qquad(N\ge1),
```

  and for $`N\ge N_0`$ and $`d\ge C_dL`$, $`V^{\mathbb R}_{N,d}\ge\frac1{3600}N^{-p_\dagger}\exp[-a_\dagger L^2/d-C(L^{3/2}/d+L^3/d^2)]`$ with $`1.5570593\lt p_\dagger\lt 1.5570595`$ and $`a_\dagger\lt 8/9`$.
- **Logarithmic and sublogarithmic dimensions:** Explicit exponent curves govern $`d_N/\log N\to c\in(0,\infty)`$, and when $`d\to\infty`$ with $`d=o(\log N)`$,

```math
\begin{aligned}
\log\bigl(N^2V^+_{N,d}\bigr)&\ge g_*d-O(\sqrt d)\quad(g_*\approx0.2546088726),\\
\log\bigl(N^2V^{\mathbb R}_{N,d}\bigr)&\ge\frac{90207}{1880000}d-O(\sqrt d).
\end{aligned}
```

- **Constructive upper bounds:** For every $`d\ge1`$, $`V^+_{N,d}\le\frac{1+\sqrt2}{8}(N+1)^{-s}`$ for all $`N\ge1`$, and

```math
V^+_{N,d}\le0.211556239176(N+1)^{-s}\qquad(N\ge2^{21}-1=2097151).
```

- **Step signs:** For $`h\in\mathbb R^N`$, define $`h_+\in[0,\infty)^N`$ by $`(h_+)_i=\max(h_i,0)`$. Deleting negative steps cannot increase the one-dimensional worst case ($`W_{N,1}(h)\ge W_{N,1}(h_+)`$), so negative steps cannot reduce the scalar minimax value ($`V^{\mathbb R}_{N,1}=V^+_{N,1}`$ for all $`N\ge1`$). In every dimension $`d\ge1`$, $`V^{\mathbb R}_{N,d}=V^+_{N,d}`$ for $`1\le N\le5`$.

The unrestricted nonnegative polynomial exponent $`s`$ is due to [Altschuler–Parrilo](https://doi.org/10.1007/s10107-024-02164-2) (upper bound) and [Ye–Liu](https://arxiv.org/abs/2609.09152v1) (lower bound up to $`\exp[-O(\sqrt{\log N\log\log N})]`$). [Grimmer–Shu–Wang](https://arxiv.org/abs/2410.16249v2) developed the schedule composition recursion used for the upper bounds and established the coefficient $`0.21156`$ for $`N\ge2^{18}-1`$; concurrent work of [Zhang–Jiang](https://arxiv.org/abs/2410.12395v2) constructed the same schedules by concatenation.

### The quadratic–Huber elliptic constant

[An elliptic constant in lower bounds for gradient descent](notes/quadratic-huber-constant/quadratic-huber-constant.tex) solves the asymptotic minimization of the lower-bound envelope $`E_N`$ obtained by testing schedules on scalar quadratics and affine-trajectory Huber functions. Its asymptotic constant $`C_{\rm QH}=\lim_{N\to\infty}N^2E_N`$ satisfies

```math
0.304194775980\lt C_{\rm QH}\lt 0.304194775981,
```

is characterized by complete elliptic integrals, and yields the universal lower bound

```math
V^+_{N,d}\ge V^{\mathbb R}_{N,d}\ge E_N\ge\frac{c}{(N+1/2)^2+4c/3},
\qquad c=0.304194775980,
```

for every $`N\ge1`$ and $`d\ge1`$.

### Dimension dependence for prescribed schedules

- [Three-step dimension gaps for gradient descent](notes/three-step-dimension-gaps/three-step-dimension-gaps.tex) represents $`W_{N,1}(h)`$ for any $`h\in\mathbb R^N`$ as the maximum of finitely many quadratic programs over order polytopes, yielding a finite rational stationarity enumeration whenever $`h\in\mathbb Q^N`$. At $`a=(9/5,249/100,123/100)`$, $`W_{3,1}(a)=25/602`$. On the cube $`\lVert h-a\rVert_\infty\le1/59`$, fixed planar gradients and function values interpolate along every schedule's trajectory to achieve terminal gap $`C=47267401/737500000\gt W_{3,1}(h)`$, and $`1/59`$ is the maximal radius for these gradients and terminal target $`C`$. On the cube $`\lVert h-a\rVert_\infty\le3/196`$, a single fixed planar function $`f^\circ`$ chosen before $`h`$ satisfies $`f^\circ(z_3^h)-f^\circ(0)\gt W_{3,1}(h)`$.
- [Dimension gaps for positive gradient-descent schedules from horizon three onward](notes/all-horizon-dimension-gaps/all-horizon-dimension-gaps.tex) uses the same planar witness $`f^\circ`$ to construct, for every $`M\ge3`$, an open cube of strictly positive $`M`$-step schedules with $`W_{M,2}(h)-W_{M,1}(h)\gt 279736767/15050000000`$, as well as a single infinite positive schedule whose $`M`$-step prefix satisfies this separation for every $`M\ge3`$.
- [An $`(N+1)`$-dimensional bound for the terminal objective of gradient descent](notes/terminal-dimension-ceiling/terminal-dimension-ceiling.tex) proves by orthogonal projection onto the span of $`x_0-x_\star`$ and the $`N`$ preterminal gradients that $`W_{N,d}(h)=W_{N,\min\{d,N+1\}}(h)`$ for all $`N\ge0`$, $`h\in\mathbb R^N`$, and $`d\ge1`$.

### Open questions

- **Rates in fixed and large dimensions:** What is the exact asymptotic minimax rate in fixed dimension $`d\ge2`$? In high dimensions, our nonnegative lower bound and the $`O(N^{-s})`$ upper bound differ by $`(\log N)^{-\kappa_0}`$ when $`d\ge c_0(\log N)^2`$ and also by the dimension-penalty factor $`\exp[-a_+(\log N)^2/d-C(\log N)^3/d^2]`$ when $`\log N\ll d\ll(\log N)^2`$; for real schedules, the full-dimensional lower exponent $`p_\dagger\approx1.55706`$ remains above $`s\approx1.27155`$.
- **Negative steps in higher dimensions:** Does $`V^{\mathbb R}_{N,d}=V^+_{N,d}`$ hold for nonseparable objectives when $`d\ge2`$ and $`N\ge6`$?
- **The scalar minimax limit:** Does $`\lim_{N\to\infty}N^2V^+_{N,1}`$ exist, and does $`\liminf_{N\to\infty}N^2V^+_{N,1}`$ equal $`C_{\rm QH}`$ or a strictly larger constant forced by general piecewise-quadratic scalar functions?

## Building PDFs and running verification

Current PDFs are built as artifacts by the [Papers workflow](https://github.com/epicycloids/gradient-descent-dimension-gaps/actions/workflows/papers.yml). To compile and retain all five PDFs locally in `dist/`, run:

```sh
mkdir -p dist
for tex in notes/*/*.tex; do
  (cd "$(dirname "$tex")" && for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory "$OLDPWD/dist" "$(basename "$tex")" >/dev/null
  done)
done
```

(or run `tectonic -X compile --outdir dist "$tex"` for each manuscript).

To verify the entire repository from the root, run:

```sh
./verify.sh
```

This checks all SHA-256 manifests, runs all five computational supplements, and test-builds the five manuscripts in a temporary directory using `pdflatex`. Pass `--no-latex` to skip the `pdflatex` builds, or `--quick` to verify the SHA-256 digest of the large composition-tree archive without replaying its $`8{,}388{,}604`$ joins and $`2{,}097{,}152`$ dyadic seed inequalities.

| Supplement | Scope |
|---|---|
| [Joint horizon–dimension bounds](supplement/joint-horizon-dimension/README.md) | $`256`$-bit interval enclosures for the real-step critical parameters and exact integer verification of the composition-tree upper bounds. |
| [Quadratic–Huber constant](supplement/quadratic-huber/README.md) | Exact rational series enclosures for complete elliptic integrals certifying $`q_*`$ and $`C_{\rm QH}`$. |
| [Scalar schedules](supplement/scalar-schedules/README.md) | Exact rational evaluation of $`W_{3,1}(h)`$ across the $`9{,}780`$ candidate stationarity systems per schedule and the $`21`$-box covering certificate for four-step nonnegative schedules. |
| [Robust interpolation](supplement/robust-interpolation/README.md) | Exact rational verification of the $`160`$ vertex interpolation slacks, conjugate slacks, and trajectory perturbation bounds on the three-step schedule cubes. |
| [All-horizon dimension gaps](supplement/all-horizon-dimension-gaps/README.md) | Exact rational verification of the perturbation and summable-tail inequalities for horizons $`M\ge3`$. |

Verification requires Python 3.11+ and `uv`, using the locked environment in [pyproject.toml](pyproject.toml) and [uv.lock](uv.lock); no external optimization solver is used. Local LaTeX verification in `./verify.sh` uses `pdflatex`, whereas the CI workflow compiles the release PDFs with Tectonic.

The manuscripts and documentation are licensed under CC BY 4.0, and the verification code and certificate data are licensed under the MIT License; see [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff).

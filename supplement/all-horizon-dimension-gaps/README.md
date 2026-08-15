# Exact checker for the all-horizon extension

This directory contains a dependency-free rational checker for the arithmetic in
the all-horizon extension of the three-step dimension gap. The underlying
scalar certificate is recorded in
[`../dimension-gap`](../dimension-gap/README.md), while the fixed planar
conjugate seed and its interpolation inequalities are checked in
[`../robust-interpolation`](../robust-interpolation/README.md).

For every integer horizon \(M\geq3\), the extension starts from

\[
\bar h^{(M)}=
\left(\frac95,\frac{249}{100},\frac{123}{100},0,\ldots,0\right)
\]

and uses

\[
G=\frac{303889}{12500000},
\qquad
\rho_M=\frac{G}{20M}.
\]

Using only exact rational arithmetic, the checker verifies that:

- the center lower and upper bounds differ by exactly \(G>0\);
- \(\rho_M<1/100\), \(149/100+\rho_M<3/2\), and
  \((2M-3)\rho_M<G/10<1/10\) for every \(M\geq3\);
- the binomial/geometric estimate

  \[
  (1+\rho_M)^{2M-3}
  \leq \frac{1}{1-(2M-3)\rho_M}
  <\frac{10}{9}
  \]

  has the required hypotheses;
- the resulting continuity error is strictly below \(G/8\), leaving a
  scalar-versus-witness separation greater than \(3G/4\);
- translating the padded cube produces a full-dimensional cube of positive
  schedules; and
- the summable positive-tail budget is
  \(G/(4(149/100)^2)=303889/111005000\), leaving separation at least
  \(3G/4\).

The arbitrary-horizon entry point uses a symbolic geometric majorant rather
than constructing a horizon-sized power, so even very large integer horizons
remain inexpensive to check.

The repository-level `pyproject.toml` and `uv.lock` govern this checker and all
other Python entry points in the collection. From the repository root, run:

```console
uv run --frozen python \
  supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py
uv run --frozen python \
  supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py 1000000
uv run --frozen python -m unittest \
  supplement/all-horizon-dimension-gaps/test_all_horizon_gap.py
```

To verify the note and supplement bytes recorded with this release, run
`sha256sum -c SHA256SUMS` from this directory.

The checker verifies the finite arithmetic after the mathematical inputs have
been supplied. The interpolation construction, scalar box-cover certificate,
trajectory stability argument, passage to suprema, and positive-tail argument
are proved or cited in the accompanying notes; they are not delegated to this
script. The program uses explicit validation rather than Python assertions
and rejects optimized execution, so its checks cannot be disabled with
`python -O`.

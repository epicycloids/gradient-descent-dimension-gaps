# Exact verification of dimension gaps at every horizon

This checker verifies the rational arithmetic in
[Dimension gaps at every horizon](../../notes/all-horizon-dimension-gaps/all-horizon-dimension-gaps.tex).
The extension uses the three-step
[scalar upper-bound certificate](../dimension-gap/README.md) and the
[planar function and interpolation inequalities](../robust-interpolation/README.md)
from the robust-interpolation supplement.

For every integer horizon $M\geq3$, the extension starts from

$$
\bar h^{(M)}=
\left(\frac95,\frac{249}{100},\frac{123}{100},0,\ldots,0\right)
$$

and uses

$$
G=\frac{303889}{12500000},
\qquad
\rho_M=\frac{G}{20M}.
$$

Using only exact rational arithmetic, the checker verifies that:

- at the center schedule, the planar lower bound
  $L=828889/12500000$ exceeds the scalar upper bound $U=21/500$ by
  exactly $G>0$;
- $\rho_M<1/100$, $149/100+\rho_M<3/2$, and
  $(2M-3)\rho_M<G/10<1/10$ for every $M\geq3$;
- the geometric-series estimate

  $$
  (1+\rho_M)^{2M-3}
  \leq \frac{1}{1-(2M-3)\rho_M}
  <\frac{10}{9}
  $$

  applies;
- the error bound for perturbing the schedule is strictly below $G/8$,
  so the planar lower bound remains more than $3G/4$ above the scalar
  upper bound;
- shifting the center and reducing the radius of the schedule cube gives a
  full-dimensional cube of positive schedules; and
- the bound on the sum of the positive tail step sizes is
  $G/(4(149/100)^2)=303889/111005000$, with a remaining gap of at least
  $3G/4$.

For a supplied horizon, the program evaluates the rational geometric-series
bound above without computing the power $(1+\rho_M)^{2M-3}$.

The checker uses only the Python standard library. The root
[pyproject.toml](../../pyproject.toml) and [uv.lock](../../uv.lock) specify the
shared environment for the collection. From the collection root, run:

```console
uv run --frozen python \
  supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py
uv run --frozen python \
  supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py 1000000
uv run --frozen python -m unittest \
  supplement/all-horizon-dimension-gaps/test_all_horizon_gap.py
```

The optional integer argument selects the horizon; its default is $M=3$.
To check the manuscript and supplement files against the release checksums, run
`sha256sum -c SHA256SUMS` from this directory.

The manuscript proves or cites the interpolation construction, the scalar
covering argument, trajectory stability, the passage to suprema, and the
positive-tail argument that justify these finite checks. The program uses
explicit validation and rejects `python -O`.

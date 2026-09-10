# Dimension gaps at every horizon

This supplement checks the rational calculations in [Dimension gaps for positive gradient-descent schedules from horizon three onward](../../notes/all-horizon-dimension-gaps/all-horizon-dimension-gaps.tex). The proof uses the three-step [scalar value](../scalar-schedules/README.md) and [planar interpolating function](../robust-interpolation/README.md).

For each integer $M\ge3$, the construction starts from

$$
\bar h^{(M)}=\left(\frac95,\frac{249}{100},\frac{123}{100},0,\ldots,0\right),
\qquad
G=\frac{93245589}{3762500000},
\qquad
\rho_M=\frac{G}{20M}.
$$

The checker verifies the following exact bounds:

- The planar center value $L=828889/12500000$ and scalar value $U=25/602$ satisfy $L-U=G>0$.
- With $q=149/100$, the uniform perturbation error on the radius-$\rho_M$ cube is bounded by $M\rho_M(q+\rho_M)^2(1+\rho_M)^{2M-3}<G/8$. The resulting scalar upper bound is $U+G/8=191892227/4300000000$, and the planar lower bound is $L-G/8=1902719123/30100000000$. Their difference is $3G/4$.
- Moving each tail coordinate of the center to $\rho_M/2$ and reducing the cube radius to $\rho_M/4$ gives positive schedules throughout the cube.
- An infinite positive tail with sum $S_0=G/(4q^2)=93245589/33412505000$ preserves a gap greater than $3G/4$ at every finite prefix of at least three steps.

For a supplied horizon, the program checks $(2M-3)\rho_M<G/10<1/10$ and evaluates the rational bound

$$
(1+\rho_M)^{2M-3}
\le \frac{1}{1-(2M-3)\rho_M}<\frac{10}{9}.
$$

It does not construct the power on the left. The binomial estimate and the stability arguments are proved in the paper.

From the collection root, run:

```console
uv run --frozen python \
  supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py
uv run --frozen python \
  supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py 1000000
uv run --frozen python -m unittest \
  supplement/all-horizon-dimension-gaps/test_all_horizon_gap.py
```

The optional integer argument selects the horizon; the default is $M=3$. The checker uses the Python standard library and rejects `python -O`. The shared environment is specified by the root [pyproject.toml](../../pyproject.toml) and [uv.lock](../../uv.lock). From this supplement directory, `sha256sum -c SHA256SUMS` checks the release files.

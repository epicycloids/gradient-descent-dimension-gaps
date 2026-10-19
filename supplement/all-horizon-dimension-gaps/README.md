# All-horizon dimension gaps

This supplement verifies the exact rational calculations in [Dimension gaps for positive gradient-descent schedules from horizon three onward](../../notes/all-horizon-dimension-gaps/all-horizon-dimension-gaps.tex), building on the three-step [scalar evaluation](../scalar-schedules/README.md) and [planar interpolating witness](../robust-interpolation/README.md).

For each integer horizon $`M\ge3`$, the construction starts from the zero-padded center schedule

```math
\bar h^{(M)}=\left(\frac95,\frac{249}{100},\frac{123}{100},0,\ldots,0\right)\in\mathbb R^M,
\qquad
G=\frac{93245589}{3762500000},
\qquad
\rho_M=\frac{G}{20M}.
```

The verification script checks the following exact rational identities and inequalities:

- At the three-step seed $`a=(9/5,249/100,123/100)`$, the planar center value $`L=828889/12500000`$ and the exact scalar worst case $`U=25/602`$ satisfy $`L-U=G\gt 0`$.
- With $`q=149/100`$ and the geometric majorant $`(1+\rho_M)^{2M-3}\le(1-(2M-3)\rho_M)^{-1}\lt 10/9`$, the uniform perturbation bound on $`\lVert h-\bar h^{(M)}\rVert_\infty\le\rho_M`$ satisfies $`\varepsilon_M(\rho_M)=M\rho_M(q+\rho_M)^2(1+\rho_M)^{2M-3}\lt G/8`$. This yields the scalar upper bound $`U+G/8=191892227/4300000000`$ and the planar lower bound $`L-G/8=1902719123/30100000000`$, separated by $`3G/4=279736767/15050000000`$.
- Shifting each tail center coordinate to $`\rho_M/2`$ and taking cube radius $`\rho_M/4`$ produces a closed cube of strictly positive $`M`$-step schedules inside $`\lVert h-\bar h^{(M)}\rVert_\infty\le\rho_M`$.
- Appending an infinite positive geometric tail $`h_{3+n}^\infty=S_0/2^n`$ ($`n\ge1`$) of total sum $`S_0=G/(4q^2)=93245589/33412505000`$ preserves a planar–scalar separation exceeding $`3G/4`$ at every finite prefix of length $`M\ge3`$.

From the repository root, run:

```sh
uv run --frozen python supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py
uv run --frozen python supplement/all-horizon-dimension-gaps/verify_all_horizon_gap.py 1000000
uv run --frozen python -m unittest supplement/all-horizon-dimension-gaps/test_all_horizon_gap.py
```

The optional integer argument specifies the horizon $`M\ge3`$ (default $`M=3`$). The verifier uses only the Python standard library and requires assertions to be enabled. From this directory, `sha256sum -c SHA256SUMS` checks the supplement manifest.

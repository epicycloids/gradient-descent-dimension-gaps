# Three-step interpolation and perturbation bounds

This supplement verifies the exact rational calculations in [Three-step dimension gaps for gradient descent](../../notes/three-step-dimension-gaps/three-step-dimension-gaps.tex). Both planar constructions are centered at the schedule $`a=(9/5,249/100,123/100)`$, where the [scalar supplement](../scalar-schedules/README.md) certifies $`W_{3,1}(a)=25/602`$, and share the same planar initial point $`x_0`$ and gradients $`g_0,g_1,g_2,g_3`$.

- **Schedule-dependent interpolants on $`\lVert h-a\rVert_\infty\le1/59`$:** Fixed function values $`(F_i)`$ satisfy all $`20`$ directed smooth-convex interpolation inequalities at each of the $`8`$ vertices of the cube ($`160`$ vertex slacks in total) and yield terminal value $`C=47267401/737500000`$, strictly above the uniform scalar upper bound $`S=15507969961/242347220000`$. The direct edge constraint $`\star\to3`$ has center margin $`32741/14750000`$ and $`\ell_1`$-sensitivity $`32741/250000`$, proving that $`1/59`$ is the exact maximal cube radius for this geometry and terminal target $`C`$.
- **A single fixed planar witness on $`\lVert h-a\rVert_\infty\le3/196`$:** The explicit Fenchel conjugate $`f^\circ`$ built from the five quadratic branches at the center schedule has center terminal value $`L=828889/12500000`$ and satisfies $`f^\circ(z_3^h)-f^\circ(0)\gt 770017/12500000\gt 1231939801/20000000000\gt W_{3,1}(h)`$ throughout the cube.

From the repository root, run:

```sh
uv run --frozen python supplement/robust-interpolation/verify_robust_potential_gap.py
uv run --frozen python -m unittest supplement/robust-interpolation/test_robust_potential_gap.py
```

The verifier uses only the Python standard library and requires assertions to be enabled. From this directory, `sha256sum -c SHA256SUMS` checks the supplement manifest.

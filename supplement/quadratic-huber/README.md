# Quadratic–Huber elliptic constant

This supplement verifies the rational interval enclosures for [An elliptic constant in lower bounds for gradient descent](../../notes/quadratic-huber-constant/quadratic-huber-constant.tex).

From the repository root, run:

```sh
uv run --frozen python supplement/quadratic-huber/verify.py
```

(or run `python3 verify.py` directly from this directory). The script uses only Python's standard library (`fractions.Fraction`) and prints:

```text
PASS: 0.58413072912712 < q_* < 0.58413072912713
PASS: 0.304194775980 < C < 0.304194775981
```

For $`v(q)=2E(q)-K(q)`$ and $`H(q)=K(q)/v(q)-1+2q^2-v(q)^2`$, the verifier bounds the power series of the complete elliptic integrals $`K(q)`$ and $`E(q)`$ through degree $`60`$ in $`q^2`$ with explicit geometric series remainders, encloses $`\pi`$ via alternating partial sums in Machin's identity $`\pi=16\arctan(1/5)-4\arctan(1/239)`$, and checks that $`v(q_+)\gt 0`$ and $`H(q_-)\lt 0\lt H(q_+)`$ at the rational endpoints $`q_-=0.58413072912712`$ and $`q_+=0.58413072912713`$. By the strict monotonicity of $`H(q)`$ and $`K(q)/v(q)`$ on $`(0,q_0)`$ proved in the paper, this certifies the enclosures for $`q_*`$ and $`C=\frac18(K(q_*)/v(q_*))^2`$.

The checks do not rely on `assert` statements and remain active under `python -O`. From this directory, `sha256sum -c SHA256SUMS` checks the supplement manifest.

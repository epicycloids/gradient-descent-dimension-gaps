# Quadratic--Huber lower bound

This supplement contains the rational certificate for
[An elliptic constant in lower bounds for gradient descent](../../notes/quadratic-huber-constant/quadratic-huber-constant.tex).

From this directory, run:

```sh
python3 verify.py
```

The program uses only Python's standard library and prints:

```text
PASS: 0.58413072912712 < q_* < 0.58413072912713
PASS: 0.304194775980 < C < 0.304194775981
```

The elliptic integrals use the modulus `q`. The verifier bounds their
power series through degree 60 with explicit geometric tails, encloses
`pi` using rational alternating sums in Machin's identity, and checks
opposite signs of the scalar equation at rational endpoints. The
monotonicity proved in the paper then places its unique root between
those endpoints. The resulting interval for the constant is compared
directly with the displayed rational decimal bounds.

The checks remain active with Python's `-O` option. No third-party
packages, external data, or network access are required.

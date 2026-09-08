# What the exact checker establishes

This supplement uses exact rational arithmetic to verify the scalar
upper-bound certificate in
[Three-step dimension gaps for gradient descent](../../notes/three-step-dimension-gaps/three-step-dimension-gaps.tex).

In the paper's notation, $W_d(h)$ is the normalized worst terminal
objective gap in dimension $d$ for the three-step schedule $h$.

## Scalar path transcript

The [model](compute/path_cover.py) fixes the schedule and target

$$
  a=\left(\frac95,\frac{249}{100},\frac{123}{100}\right),
  \qquad
  U=\frac{21}{500},
$$

and the four-dimensional root box

$$
  [0,1]\times[-4/5,1]\times[-149/100,149/125]^2.
$$

It contains ten pairwise feasibility polynomials and sixteen directed path
polynomials.

The [transcript verifier](compute/verify_path_certificate.py) checks:

- the certificate schema, fixed schedule, target, and root box;
- the hash of the exact imported model source;
- the grammar and indices of every transcript token;
- every rational midpoint split;
- every infeasibility leaf by a strictly negative upper enclosure;
- every path leaf by an upper enclosure at most $21/500$;
- the absence of missing boxes and extra tokens; and
- stability of the model and verifier source during replay.

A successful replay certifies that the transcript covers the entire root
box. The paper uses this finite covering statement to conclude
$W_1(a)\leq21/500$. The model hash embedded in the transcript identifies
the model source; the [release manifest](SHA256SUMS) records the versions of
the certificate and verifier as well.

Reproduction requires the saved transcript and its verifier; the generator
that found the subdivision need not be rerun.

The frozen transcript contains $15{,}605$ tokens: $7{,}802$ splits,
$3{,}694$ infeasible leaves, and $4{,}109$ path-bound leaves. Its maximum
depth is $43$.

## Mathematical inputs

The paper and its cited primary sources supply:

- the smooth-convex interpolation theorem;
- the normalization from an arbitrary scalar initial point to $x_0=1$;
- the derivation of the scalar root box and the sixteen path inequalities;
- the analytic schedule-stability lemma.

The finite checks for the paper's planar constructions are in the
[robust-interpolation supplement](../robust-interpolation/README.md).
The scalar certificate establishes the stated upper bound for one fixed
schedule. Minimax separation, schedule optimality, and the exact value of
$W_2(h)$ are outside this computation.

## Reproduction

From the collection root, run:

    (cd supplement/dimension-gap && sha256sum -c SHA256SUMS)

    uv run --frozen python \
      supplement/dimension-gap/compute/verify_path_certificate.py \
      supplement/dimension-gap/compute/path-cover.json

    uv run --frozen python -m unittest discover \
      -s supplement/dimension-gap/compute -p 'test_*.py' -v

This checker uses only the Python standard library. The root
[pyproject.toml](../../pyproject.toml) requires Python 3.11 or newer and
includes python-flint 0.9.0 for the joint-bounds supplement. Together with
[uv.lock](../../uv.lock), it specifies the shared environment for the
collection. The release manifests record both environment files; the
Python requirement specifies a supported version range rather than one
interpreter build.

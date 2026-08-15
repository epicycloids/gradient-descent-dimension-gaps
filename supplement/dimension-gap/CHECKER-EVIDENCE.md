# What the exact checker establishes

This supplement accompanies the paper *Three-step dimension gaps for
gradient descent*. Its programs use exact rational arithmetic. They
separate finite arithmetic checks from the mathematical arguments that give
those checks their meaning.

In the paper's notation, \(W_d(h)\) is the normalized worst terminal
objective gap in dimension \(d\) for the three-step schedule \(h\).

## Scalar path transcript

The scalar bundle fixes

\[
  a=\left(\frac95,\frac{249}{100},\frac{123}{100}\right),
  \qquad
  U=\frac{21}{500},
\]

the four-dimensional rational root box, ten pairwise feasibility
polynomials, and sixteen directed path polynomials.

The transcript verifier checks:

- the certificate schema, fixed schedule, target, and root box;
- the hash of the exact imported model source;
- the grammar and indices of every transcript token;
- every rational midpoint split;
- every infeasibility leaf by a strict negative upper enclosure;
- every path leaf by an upper enclosure at most \(21/500\);
- the absence of missing boxes and extra tokens; and
- stability of the model and verifier source during replay.

If the replay succeeds, the transcript covers the entire root box and proves
the finite covering statement used for \(W_1(a)\leq21/500\). The release
manifest separately pins the certificate, model source, and verifier source;
the model-hash field inside the certificate is not a substitute for that
external three-file pin.

The generator that found the subdivision is not proof evidence and need not
be rerun.

The frozen transcript contains \(15{,}605\) tokens: \(7{,}802\) splits,
\(3{,}694\) infeasible leaves, and \(4{,}109\) path-bound leaves. Its maximum
depth is \(43\).

## What the programs do not prove

The programs do not prove:

- the smooth-convex interpolation theorem;
- the normalization from an arbitrary scalar initial point to \(x_0=1\);
- the derivation of the scalar root box or the sixteen path inequalities;
- the analytic schedule-stability lemma;
- any planar interpolation fact — the finite checks for the paper's planar
  constructions live in [../robust-interpolation](../robust-interpolation);
- any minimax separation, optimal schedule, or exact value of \(W_2(h)\); or
- novelty or priority relative to the literature.

The preceding mathematical steps are supplied by the paper or by the primary
sources it cites. No novelty or priority claim is made.

## Reproduction

From the repository root, the intended commands are

    (cd supplement/dimension-gap && sha256sum -c SHA256SUMS)

    uv run --frozen python \
      supplement/dimension-gap/compute/verify_path_certificate.py \
      supplement/dimension-gap/compute/path-cover.json

    uv run --frozen python -m unittest discover \
      -s supplement/dimension-gap/compute -p 'test_*.py' -v

The declared runtime has no third-party dependencies. The repository-level uv
project and lockfile govern all three supplements and are bound by the release
manifests; the supported Python range is recorded rather than one exact
interpreter build.

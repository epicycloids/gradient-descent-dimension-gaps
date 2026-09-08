# Exact verification of the scalar upper bound

This supplement accompanies
[Three-step dimension gaps for gradient descent](../../notes/three-step-dimension-gaps/three-step-dimension-gaps.tex).
It contains the released [scalar path transcript](compute/path-cover.json),
the [exact model](compute/path_cover.py) identified by the transcript's source
hash, a [verifier](compute/verify_path_certificate.py) that rejects malformed
or incomplete input, and [regression tests](compute/test_path_cover.py).
The transcript records a subdivision of the scalar model's root box and the
bound used at each leaf.

[Checker evidence](CHECKER-EVIDENCE.md) gives the finite covering statement,
the recorded subdivision counts, and the mathematical inputs supplied by the
paper and its cited sources.

From the collection root, check the release hashes and replay the certificate:

    (cd supplement/dimension-gap && sha256sum -c SHA256SUMS)

    uv run --frozen python \
      supplement/dimension-gap/compute/verify_path_certificate.py \
      supplement/dimension-gap/compute/path-cover.json

Run the regression tests:

    uv run --frozen python -m unittest discover \
      -s supplement/dimension-gap/compute -p 'test_*.py' -v

The checker uses only the Python standard library. The root
[pyproject.toml](../../pyproject.toml) requires Python 3.11 or newer and, with
[uv.lock](../../uv.lock), specifies the shared environment for the collection.

The scalar model, verifier, and transcript are versioned together in
[SHA256SUMS](SHA256SUMS). Editing the model source changes its hash, so it
will no longer match the model hash stored in the released transcript. The
paper's planar constructions have a separate
[interpolation checker](../robust-interpolation/README.md).

# Exact verification supplement

This supplement accompanies
[Three-step dimension gaps for gradient descent](../../notes/three-step-dimension-gaps/three-step-dimension-gaps.tex).
It contains:

- the scalar path transcript released with the paper;
- the exact scalar model source pinned by that transcript;
- a transcript verifier that rejects malformed or incomplete input;
- focused regression tests;
- the repository-level uv project declaring Python 3.11 or newer and no
  third-party runtime dependencies; and
- a SHA-256 release manifest.

[CHECKER-EVIDENCE.md](CHECKER-EVIDENCE.md) states precisely what the finite
calculations establish and which mathematical arguments remain in the paper
or its cited sources.

From the repository root, replay the exact certificate with

    (cd supplement/dimension-gap && sha256sum -c SHA256SUMS)

    uv run --frozen python \
      supplement/dimension-gap/compute/verify_path_certificate.py \
      supplement/dimension-gap/compute/path-cover.json

Run the focused tests with

    uv run --frozen python -m unittest discover \
      -s supplement/dimension-gap/compute -p 'test_*.py' -v

The root `pyproject.toml` and `uv.lock` govern this checker and the other two
supplements. The scalar model, verifier, and transcript are versioned together.
Refactoring the model changes its hash and invalidates the released
transcript. The exact checker for the paper's planar constructions is in
[../robust-interpolation](../robust-interpolation/README.md). Generated
virtual environments, Python bytecode, TeX build products, and other local
state are not part of the supplement.

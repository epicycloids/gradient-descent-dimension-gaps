# Gradient-descent schedule notes

[![Papers](https://github.com/epicycloids/gradient-descent-dimension-gaps/actions/workflows/papers.yml/badge.svg)](https://github.com/epicycloids/gradient-descent-dimension-gaps/actions/workflows/papers.yml)

Current tagged release: version 0.1.0 (August 2026).

## Read the papers

Download the compiled PDFs directly; no cloning or LaTeX installation is
required:

- [Three-step dimension gaps for gradient descent (PDF)](https://github.com/epicycloids/gradient-descent-dimension-gaps/releases/latest/download/three-step-dimension-gaps.pdf)
- [Dimension gaps for positive gradient-descent schedules from horizon three onward (PDF)](https://github.com/epicycloids/gradient-descent-dimension-gaps/releases/latest/download/all-horizon-dimension-gaps.pdf)
- [An (N+1)-dimensional ceiling for the terminal objective of gradient descent (PDF)](https://github.com/epicycloids/gradient-descent-dimension-gaps/releases/latest/download/terminal-dimension-ceiling.pdf)

This repository is a work-in-progress research collection, not a closed
monograph. As the investigation continues, further results, notes, examples,
and verification supplements may be added, and the organization of the
collection may evolve. Each tagged release is a stable snapshot: its claims
and supporting artifacts are those contained in that tag.

These are companion notes on gradient descent with a prescribed finite step
schedule, centered on one certified phenomenon: for a fixed schedule, the
worst-case terminal objective value can depend on the ambient dimension.
Each note is a standalone LaTeX document that states its own hypotheses and
scope. This page gives a reading order, the dependencies among the notes,
and the exact-verification supplements.

## The dimension-gap thread

The two notes in this thread share one rational three-step schedule,
$a = (9/5,\ 249/100,\ 123/100)$, and one fixed planar witness geometry.

1. [Three-step dimension gaps for gradient descent](notes/three-step-dimension-gaps/three-step-dimension-gaps.tex)
   — the canonical paper; start here. Two certified theorems distinguish
   how the planar witness may depend on the schedule. For every schedule
   $h$ in the closed cube of radius $1/59$ around $a$, one fixed vector of
   sampled function values is interpolable along the schedule's
   trajectory, and $W_1(h) < S < C \leq W_2(h)$ with explicit rational
   constants; the interpolating function may vary with the schedule, and
   $1/59$ is exactly the largest centered radius for this geometry and
   terminal target. Separately, one explicit convex function with a
   $1$-Lipschitz gradient, fixed before the schedule is chosen, witnesses
   the gap simultaneously for every schedule in the closed cube of radius
   $3/196$. The paper contains the exact scalar box-cover certificate
   $W_1(a) \leq 21/500$, the scalar schedule-transfer estimate, and the
   robust shortest-path formulas — sampled function values as vertex
   potentials on a directed graph — that organize both certificates.
2. [Dimension gaps for positive gradient-descent schedules from horizon three onward](notes/all-horizon-dimension-gaps/all-horizon-dimension-gaps.tex)
   — the same fixed function carries the gap beyond horizon three: a
   full-dimensional cube of strictly positive $M$-step schedules for every
   finite horizon $M \geq 3$, and one infinite positive schedule whose
   every prefix of length at least three exhibits the gap. It imports the
   canonical paper's three-step seed as a compact certified interface.

Every dimension-gap inequality compares $W_1(h)$ and $W_2(h)$ at the same
prescribed schedule $h$, although the witness function may be fixed before
the schedule varies. No note compares minimax values after optimizing the
schedule, evaluates $W_2(h)$ exactly, or identifies an optimal schedule.
Except for the canonical paper's exact $1/59$ radius for its fixed
geometry and terminal target, the stated neighborhood radii are not
claimed largest.

## A general structural note

- [An (N+1)-dimensional ceiling for the terminal objective of gradient descent](notes/terminal-dimension-ceiling/terminal-dimension-ceiling.tex)
  concerns the structure of the worst-case problem rather than the
  three-step construction, and is independent of the thread. It shows that
  the unrestricted supremum of the terminal objective gap equals the
  dimension-$(N+1)$ supremum, without requiring either supremum to be
  attained. This improves by one the $N+2$ ceiling supplied by the natural
  Gram representation for the terminal function-value objective.

## Dependencies among the notes

- The canonical three-step paper does not depend on another note, but its
  exact finite computations are supplied by
  [supplement/dimension-gap](supplement/dimension-gap) and
  [supplement/robust-interpolation](supplement/robust-interpolation), in
  addition to its cited literature.
- The all-horizon note imports the canonical paper's certified seed: the
  schedule $a$, the fixed planar pair, and the exact constants
  $U = 21/500$ and $L = 828889/12500000$.
- The terminal-dimension-ceiling note depends only on its cited
  literature.

## Exact verification supplements

The finite rational calculations needed for the stated certificates are
replayed by exact checkers. Each supplement README states precisely which
finite facts its programs establish and which mathematical arguments remain
with the notes.

The root entry point

```sh
./verify.sh
```

checks the repository-wide source manifest `SHA256SUMS` and all three
supplement release manifests, replays every exact verifier and focused
test, and builds all three notes into a disposable temporary directory,
sequentially and at low CPU priority; pass `--no-latex` to skip the builds.
After changing a file covered by a supplement manifest, update that
supplement manifest first. Then, from the repository root, regenerate the
root manifest with

```sh
git ls-files -z -- . ':(exclude)SHA256SUMS' \
  | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS
```

The root script assumes a Linux environment with GNU coreutils. One
repository-level [uv](https://docs.astral.sh/uv/) project, declared by
`pyproject.toml` and `uv.lock`, owns the Python environment for all three
supplements; no supplement has a separate environment and no verification
command bypasses the lockfile. The project requires Python 3.11 or newer and
has no third-party dependencies. The collection has been exercised with uv
0.11.6 and TeX Live 2022, and with uv 0.11.32 and TeX Live 2026; nearby
versions are expected to work.

- [supplement/dimension-gap](supplement/dimension-gap/README.md) — the
  scalar box-cover transcript behind $W_1(a) \leq 21/500$, its
  exact model source, and its verifier, with a SHA-256 release
  manifest and [a precise statement of what the replay
  establishes](supplement/dimension-gap/CHECKER-EVIDENCE.md).
- [supplement/robust-interpolation](supplement/robust-interpolation/README.md)
  — the exact checker for the canonical paper's planar constructions: the
  radius-$1/59$ potential and its direct-edge obstruction, and the fixed
  conjugate adversary on the radius-$3/196$ cube, which is also the seed
  of the all-horizon note.
- [supplement/all-horizon-dimension-gaps](supplement/all-horizon-dimension-gaps/README.md)
  — the extension arithmetic for the all-horizon note, including an
  arbitrary-horizon entry point.

## Building a note

The notes use standard LaTeX packages and can be built with either TeX Live or
Tectonic. These are system tools and are separate from the uv-managed Python
environment used by the verification supplements.

With TeX Live, run `pdflatex` three times from a note directory so that
internal references settle. For example:

```sh
cd notes/three-step-dimension-gaps
pdflatex three-step-dimension-gaps.tex
pdflatex three-step-dimension-gaps.tex
pdflatex three-step-dimension-gaps.tex
```

Alternatively, [Tectonic](https://tectonic-typesetting.github.io/) manages the
required reruns automatically:

```sh
cd notes/three-step-dimension-gaps
tectonic -X compile three-step-dimension-gaps.tex
```

The Tectonic command has been exercised with version 0.15.0. On its first run,
Tectonic may download its TeX resource bundle to its user cache. Both build
methods write a PDF beside the source by default; generated PDFs and auxiliary
files are ignored by Git.

Pushes to `main`, pull requests, and manual workflow runs execute the exact
verification and PDF build, with all three PDFs available as a workflow
artifact. Pushing a `v*` tag additionally publishes those PDFs to the matching
GitHub release. The LaTeX sources and exact verification supplements in the
tagged source tree remain the authoritative artifact.

## License and citation

The manuscripts and explanatory text are available under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Verification
software and machine-readable proof artifacts are available under the
[MIT License](https://opensource.org/license/mit). The file-level boundary is
specified in [LICENSE](LICENSE). Citation metadata are provided in
[CITATION.cff](CITATION.cff).

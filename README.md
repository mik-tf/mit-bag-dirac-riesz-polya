# Riesz means and counting functions of the massless MIT bag Dirac operator on the disk and the ball

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-23.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25571375.svg)](https://doi.org/10.5281/zenodo.25571375)
(DOI: [10.5281/zenodo.25571375](https://doi.org/10.5281/zenodo.25571375))

## Main results

The paper treats the massless Dirac operator with infinite mass boundary conditions on the unit disk and with MIT bag boundary conditions on the unit ball. N(k) counts the eigenvalues in (0,k) and W0(k) is its Weyl term.

- The integral of N from 0 to k is strictly below that of W0, for every k > 0.
- This mean obeys a two-term law with an error term on both domains.
- The inequality fails for N itself: N - W0 takes large values of both signs at arbitrarily large k.
- The smallest order from which the Riesz mean inequality holds lies in [0.653,1) for the disk and in [0.5,1) for the ball.

The exact statements are in the paper. The proofs use interval arithmetic for bounded k.

## Contents

- `paper.md`, `mit-bag-dirac-riesz-polya.pdf`: the paper.
- `intro/`: a shorter introduction.
- `figures/`: the figure and the program that draws it.
- `code/`: the interval certificates, their outputs, checksums and two floating-point tests, which are not part of the proofs.
- `PROVENANCE.md`: how the work was done.

## Verification

On Linux with gcc and Python 3 with mpmath, NumPy and SciPy:

```
cd code
sha256sum -c SHA256SUMS
mkdir -p build
BUILD=build bash run_all.sh
git diff --stat out SHA256SUMS
```

The last command shows nothing when the outputs are reproduced.

## Licenses

The paper, introduction and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).

# Quantitative Picard Rank Jumps for K3 Surfaces over Number Fields

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25772600.svg)](https://doi.org/10.5281/zenodo.25772600)

Preprint by omoriray, version 1.0.0, December 30, 2026.

[Main PDF](paper/main.pdf) | [TLMS submission](paper/tlms-submission.pdf)

## Results

For a projective K3 surface over a number field, a jump occurs when
the geometric Picard rank increases at a good reduction.

- **Theorem A** assumes potentially good reduction everywhere and even
  geometric rank rho from 2 to 16. It covers real and complex multiplication
  without any restriction on Hodge endomorphisms. At least a constant times
  `(log x / log log x)^(2/(20-rho))` distinct rational primes support jumps
  at places of norm at most x. If the supersingular locus contains a whole
  component of the induced monodromy group over F, the stronger bound
  `x^(1/[F:Q]) / log x` holds up to a constant.
- **Proposition B** specializes the component-group density formula.
  For even rank and Hodge endomorphism field Q, jumps of exactly two
  have density zero for a trivial determinant character and one half
  otherwise. Larger jumps have density zero. At odd rank every good
  reduction jumps, independently of the endomorphism field.
- **Theorem C** assumes Hodge endomorphism field Q and transcendental
  dimension at least five. Rational primes supporting supersingular
  reduction in any residue degree have density zero, with the weighted
  sum of `log(p)/p` up to T equal to `o(log T)`. Serre's estimate yields
  an upper bound of order `T / (log T)^(1+1/D_Gamma-epsilon)`, where
  D_Gamma is the analytic dimension of the compact induced image.
  No independence among conjugate representations is assumed.
- **Proposition D** constructs nested rank-two lattices for every
  `a >= 3/2`, including `b = 3`. The number of supporting primes up to x
  is asymptotic to `a^(1/a) (log x / log log x)^(1/a)`. This establishes
  sharpness for the stated inequalities. Geometric sharpness remains open.

## Classical dependencies

The argument uses the Tate theorem for K3 surfaces over finite fields,
Kuga-Satake and crystalline comparison, arithmetic intersections with
special divisors, orthogonal monodromy, Chebotarev and Minkowski's
second theorem. See the manuscript for hypotheses and references.

## Verification

With Node.js 20+, Python 3.11+ and Tectonic 0.17.0 on PATH, run

```sh
node .github/check.mjs
```

The first build may need network access to populate Tectonic's cache.
The command checks ASCII, byte-identical TeX, references and metadata,
runs the certificates, builds both PDFs and converts compressed streams
to ASCII hex. It compares decoded page commands and, when PyMuPDF is
already available, rendered RGB pixels at 144 dpi. It reports whether
the pixel comparison ran. Add `--compare-head` to compare decoded page
commands against committed PDFs when present.

Run `python -B scripts/verify_certificates.py` for the nine standard-library
suites alone. They pass 15606 assertions and detect all 20 mutations.
Tests separate synthetic Hadamard thresholds from integral Gram examples.
They cover randomized hyperbolic bases, off-axis lifts, cyclic blocks,
triality and both alternatives of the component dichotomy. The check of
the asymptotic constant uses floating point. These finite checks cannot
prove geometric inputs or asymptotic statements.

## AI assistance

AI tools assisted literature searches, development and critical review
of arguments, drafting and intermediate calculations. OpenAI Codex
assisted with verification code, typesetting and repository preparation.
The sole human author omoriray is responsible for the proofs, references,
code and final text.

## Citation

Cite omoriray, *Quantitative Picard Rank Jumps for K3 Surfaces over Number Fields*,
preprint, version 1.0.0 (2026), DOI `10.5281/zenodo.25772600` (v1.0.0: `10.5281/zenodo.25772601`). See [CITATION.cff](CITATION.cff).
The manuscript and supplementary code are distributed under the MIT license.

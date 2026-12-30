# Quantitative Picard Rank Jumps for K3 Surfaces over Number Fields

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25772600.svg)](https://doi.org/10.5281/zenodo.25772600)

Preprint by omoriray. This local revision refines Theorem C of
version 2.0.0 (December 30, 2026). The citation and archive metadata
refer to that release.

[Main PDF](paper/main.pdf) | [TLMS submission](paper/tlms-submission.pdf)

## Results

For a projective K3 surface over a number field, a jump occurs when
the geometric Picard rank increases at a good reduction.

- **Theorem A** assumes potentially good reduction everywhere and even
  geometric rank `2 <= rho <= 16`. With `a = (20-rho)/2`, the number of
  jumping places of norm at most x and the number of distinct rational
  primes below them satisfy `N_X(x) >= P_X(x) >>_X (log x / log log x)^(1/a)`.
- **Theorem B** adds the non-CM hypothesis. Among the squarefree
  integers in `(Y, 2Y]` coprime to the fixed excluded primes, every
  subset of fixed relative size at least delta admits
  `>>_X delta^(a+1) Y` distinct norms matched to distinct rational primes.
  Each norm is represented by a special endomorphism over the auxiliary
  field at a place above a jump with `log Nv <<_X Y^a log Y`.
- **Proposition 1.1** records the classical odd-rank jump at every good
  place. In even rank with Hodge endomorphism field Q, jumps of size two
  have natural density zero for a trivial determinant character and one
  half otherwise. Larger jumps have density zero.
- **Theorem C** applies to every projective K3 over a number field.
  The rational primes supporting supersingular reduction in any residue
  degree have rational natural density, positive exactly for CM surfaces.
  CM means the Mumford-Tate group is a torus, equivalently the Hodge
  endomorphism field is CM of degree `22-rho`. In this case
  `P_X(x) >>_X sqrt(x) / log x` independently of the field degree.
  For non-CM surfaces the sum of `log(p)/p` over those primes up to T
  is `o(log T)`. The bounds below imply the v2 estimate
  `O(T / (log T)^(1+1/D_Gamma-epsilon))` for every positive epsilon.
- **Proposition D** gives an abstract rank-two model for every real
  `a >= 1` with prime count asymptotic to
  `a^(1/a) (log x / log log x)^(1/a)`. The stated inequalities alone
  cannot force order `log x / log log x` for `a > 1`. At the endpoint
  the model attains this order. Geometric sharpness remains open.

### Theorem C in the non-CM case

Fix a prime ell and let `D_Gamma` be the analytic dimension of the compact
induced image. For each permutation and each cycle J, restrict its setwise
stabilizer to the blocks in J, retaining their permutation. Write x for
the restriction of an element in that permutation fiber. The exceptional
condition on J is `x^D = 1` for `D = [F:Q]! R_n`.

At a solution the rank of the power differential equals the fixed
dimension of Ad(x) on the Lie algebra of the actual projected image.
The conjugation orbit fills the local solution manifold, and restriction
is a submersion. Thus this dimension is the exact local codimension of
the cycle condition. Take the minimum `c_Gamma` over attained solutions
and cycles, skipping empty branches. The identity supplies a solution.
Componentwise properness gives `c_Gamma >= 1` without assuming independent
blocks. The union has M-dimension `D_Gamma - c_Gamma`.

With `alpha = c_Gamma / D_Gamma`, Serre (1981), Theorems 8 and 10, gives
the following upper bounds for the rational prime count up to T.

| Hypothesis | Bound | Scale |
| --- | --- | --- |
| Unconditional | `O(Li(T) / e(T)^alpha)` | `e(T) = log T / ((log log T)^2 log log log T)` |
| Tower GRH | `O(Li(T) / e_R(T)^alpha)` | `e_R(T) = sqrt(T) / (log T)^2` |

Tower GRH concerns the Dedekind zeta functions of all finite Galois
fields cut out by open normal subgroups of the induced image.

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

Run `python -B scripts/verify_certificates.py` for the standard-library tests.
Ten suites pass 14964 assertions and detect all 28 mutations.
The tests cover integral Gram matrices, lifting depths, weighted
vertex covers, invariant coroots including triality, CM Frobenius cycles
and the endpoint countermodel. The cycle suite compares the power
derivative with direct matrix differentiation, tests orbit tangents and
distinguishes diagonal from independent blocks. It also tests empty
fibers and minima over solutions. Numerical convergence checks use floating
point. These finite tests cannot prove geometric inputs or asymptotic
statements.

The archived v2.0.0 verification record reads
"Nine suites pass 14826 assertions and detect all 22 mutations."

## AI assistance

AI tools assisted literature searches, development and critical review
of arguments, drafting and intermediate calculations. OpenAI Codex
assisted with verification code, typesetting and repository preparation.
The sole human author omoriray is responsible for the proofs, references,
code and final text.

## Citation

Cite omoriray, *Quantitative Picard Rank Jumps for K3 Surfaces over Number Fields*,
preprint, version 2.0.0 (2026), concept DOI `10.5281/zenodo.25772600`.
See [CITATION.cff](CITATION.cff).
The manuscript and supplementary code are distributed under the MIT license.

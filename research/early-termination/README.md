# Discrete-log time-complexity addendum

Research working note dated 27 November 2026.

This bundle accompanies **Certified early termination and the time-complexity
bottleneck: moment relations, dense Freiman presentations, and exact Cauchy
spectra**.

## Status

The algorithmic time bounds remain conditional on the same explicit
Cauchy–Hermite contraction premise as the preceding extension note. The
elementary relation-lattice, dense-presentation, and matrix statements are
proved in the addendum.

The moment routine has an exact success certificate: the relation lattice
must have index equal to the known group order. On a successful run it
recovers the full presentation at a faster time scale. A proof of success
for every native factor-base instance, or for a substantial asymptotic
family, is not supplied. The previous worst-case fallback remains necessary.

The Python programs are finite algebraic verifications. They do not
implement the sparse tensor-contraction primitive or a complete
discrete-logarithm solver.

## Contents

- `manuscript/dlp_time_complexity_addendum.pdf`: complete 13-page research note.
- `manuscript/dlp_time_complexity_addendum.tex`: self-contained LaTeX source.
- `scripts/verify_gram_prepass.py`: seven exact integer-lattice examples,
  a comparison with two-multiplier normalization, abstract Gram ambiguity,
  and the initial quotients in the full-block failure example.
- `scripts/verify_cauchy_spectrum.py`: 36 exact rational LDU identities and
  independent two-primary Smith calculations.
- `scripts/lookup_proper_block_search.py`: the deterministic 400-candidate,
  393-retained proper-block Gram suite over small prime cyclic groups.
- `scripts/lookup_mean_convolution_checks.py`: exact cyclic-convolution
  routines and the five structured complement first-moment examples.
- `scripts/verify_additional_means.py`: the recorded 40-case random
  first-moment sample and two additional structured examples.
- `results/`: deterministic outputs and the full experiment parameter record.
- `requirements.txt`: Python dependency versions used for these checks.
- `SHA256SUMS`: integrity hashes of the other bundled files.

## Reproduce the finite calculations

The checks were run with Python 3.12.14, SymPy 1.14.0, and NumPy 2.3.5.
From this directory:

```sh
python -m pip install -r requirements.txt
python scripts/verify_gram_prepass.py
python scripts/verify_cauchy_spectrum.py
python scripts/lookup_proper_block_search.py
python scripts/lookup_mean_convolution_checks.py
python scripts/verify_additional_means.py
```

The first program returns the four cumulative index stages
(compression, total Gram, relation-coordinate pins, input/shift pins):

| Group | Cumulative indices |
|---|---|
| C2 × C2 | 8, 8, 8, 4 |
| C2 × C4 | 8, 8, 8, 8 |
| C3 × C3 | 9, 9, 9, 9 |
| C2 × C2 × C2 | 64, 32, 8, 8 |
| C4 × C4 | 32, 32, 16, 16 |
| C2 × C6 | 24, 12, 12, 12 |
| C3 × C6 | 54, 18, 18, 18 |

The separate two-multiplier baseline closes six of these seven examples;
C2 cubed still has index 32 rather than 8. Thus the cumulative table should
not be read as attributing every improvement uniquely to moments.

For the full-block C3 example with four blocks, the first normalization
has index 3^11 = 177147. The stated second normalization lowers it to 9,
still above the true order 3. The fact that every tested Gram entry is
divisible by 27 is proved by the free-block argument in the manuscript;
the program does not enumerate the enormous witness family.

The Cauchy script checks t = 1, 3, 7; k = 1, 2; and sizes
2, 3, 4, 6, 8, 12. It clears odd denominators and uses the exact determinant
valuation to isolate the two-primary lattice before computing Smith form.
The predicted individual valuations are not used to construct that lattice.

The proper-block script uses seed 2732026 and prints progress plus a final
summary. It retains 393 of 400 candidates. All retained Gram families have
the target rank N−1; 200 initial compression lattices are incomplete.
Only 190 retained cases have m-fold support density above 7/8, and 162 have
full support. None of these examples instantiates the paper's native affine
elliptic-curve factor bases.

All tuple multiplicities are retained. In particular, an unequal pair of
same-block entries has ordered multiplicity two. Input-count pins constrain
both slots of a block and are stronger than a pin on only one slot.

## Build the manuscript

With a standard LaTeX installation including Latin Modern, AMS packages,
microtype, booktabs, enumitem, xurl, fancyhdr, and hyperref:

```sh
cd manuscript
pdflatex -interaction=nonstopmode -halt-on-error dlp_time_complexity_addendum.tex
pdflatex -interaction=nonstopmode -halt-on-error dlp_time_complexity_addendum.tex
```

No bibliography database, external figures, or network access is required.

## What the addendum adds

1. A certified moment prepass with successful time
   2^{O(b/m + mb/sqrt(log b))}.
2. A complete hierarchy of pinned first moments, with depth-d cost
   2^{O((d+1)b/m + mb/sqrt(log b))}, and a precise statement of the
   generation theorem needed for a uniform improvement.
3. A dense equal-sum presentation theorem for arbitrary finite abelian
   groups, with two multipliers eliminating the block constants.
4. The exact two-adic Smith valuations
   lambda_j = 2kj + 2 v_2(j!) of the dense Cauchy tile.
5. Explicit limitations of the current counting and grouping estimates,
   plus a sufficient sparse-label-circuit hypothesis for faster time.

No literature-priority claim or formal proof-assistant certification is made.

Previous extension note:
https://github.com/long-mathematics/deterministic-discrete-logarithms

Source paper:
https://eprint.iacr.org/2026/3020


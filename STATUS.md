# Status and verification scope

Initial research note: November 27, 2026.

## What is established in the note

| Result | Status |
| --- | --- |
| Universal translation relations generate the complete relation lattice | Unconditional elementary theorem with proof |
| Sharp determinant bound for nonnegative matrices with prescribed column sums | Unconditional elementary theorem with proof |
| Smith formulas and compression for composite moduli | Unconditional integer linear algebra with proof |
| Improved space at the original time exponent | Conditional on the explicit external contraction construction and the audited arithmetic-network framework |
| Full finite abelian presentations for the supported arithmetic groups | Conditional algorithmic result; the underlying presentation theorem is unconditional |
| Reusable coordinate queries and the two parameter profiles | Conditional algorithmic results |
| Fixed-degree field extensions and dense-chart transfer | Conditional on the stated sparse-encoding and chart hypotheses |

The note supplies proofs of its new statements. It does not claim literature
priority, formal proof-assistant verification, or independent certification of
the external Cauchy–Hermite construction.

## Source version

The base paper is Liu–Zhang–Ren, IACR ePrint 2026/3020. The inspected document was
the 24-page author-hosted manuscript dated November 23, 2026. Its bytes were not
verified against the current ePrint PDF. The note identifies the upstream
construction and related work in its bibliography.

Algorithmic conclusions require the explicit construction and its quantitative
bounds. The abstract negation of ETH alone is insufficient for this dependency.

## Exact finite checks

`scripts/verify_presentations.py` uses exact SymPy integer Hermite and Smith
normal forms. `results/presentation_checks.json` records the seven checked
noncyclic groups. In each case, the complete short-relation lattice has the
expected invariant factors and final index equal to the group order. The script
also checks the sharp determinant bound, the composite Smith kernel-size
formula, divisibility of successive indices, and the logarithmic cut bound.

`make verify` reruns these checks and compares their complete output to the
recorded JSON. GitHub Actions runs the same command. These checks exercise the
finite algebraic construction; they do not implement the tensor contraction,
verify its asymptotic runtime, or replace the general proofs.

The initial compiled manuscript was rendered and visually inspected. Its final
LaTeX compilation completed without warnings or overfull/underfull boxes.

## Open targets and scope boundaries

- A smaller order for the main single-instance time exponent remains open here.
  Balancing the proved one-step bounds still gives
  $b/\sqrt{\log\log b}$; this is a limitation of that analysis, not a lower bound
  on deterministic discrete logarithms.
- The smaller-space and faster-online-query profiles are distinct. Their best
  individual bounds cannot be combined into a single claimed profile.
- Growing field-extension degrees, arbitrary abelian varieties, and class-group
  applications have not been established by the transfer argument.
- An arbitrary black-box group does not automatically satisfy the arithmetic
  encoding and dense-chart requirements.
- Known-annihilator presentation recovery assumes that a universal decomposition
  family is already available. It does not remove the separate size or counting
  requirements of the density-based factor-base construction.
- No practical cryptographic runtime claim is made.

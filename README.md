# Conditional extensions of deterministic discrete logarithm algorithms

Research notes on smaller space, complete finite abelian presentations, and
reusable coordinates in the deterministic discrete-logarithm framework of Liu,
Zhang, and Ren.

**Read the [manuscript (PDF)](manuscript/conditional_dlp_extensions.pdf).**
The [LaTeX source](manuscript/conditional_dlp_extensions.tex),
[exact verification script](scripts/verify_presentations.py), and
[recorded results](results/presentation_checks.json) are included.

## Mathematical status

The algorithmic bounds are **conditional on the explicit Cauchy–Hermite
contraction construction used by the source manuscript**. A bare assumption that
the Exponential Time Hypothesis is false does not supply that construction.
The universal translation-presentation theorem and the sharp determinant
inequality are unconditional elementary statements.

This is a research working note with written proofs. It makes no claim of
literature priority or independent certification of the external contraction
construction. The finite computations below check the algebraic mechanism;
they do not implement or validate the asymptotic tensor-contraction algorithm.
See [STATUS.md](STATUS.md) for provenance, verification scope, and open targets.

## Main results

Put $b=\lceil\log_2 p\rceil$. Under the contraction premise, a variable number of
groups in a single terminal-preserving expansion gives

$$
T_{\mathrm{pre}}(b)=2^{O(b/\sqrt{\log\log b})},\qquad
S(b)=2^{O(b\log\log b/\sqrt{\log b})}.
$$

The space exponent improves on $b/(\log b)^{1/4}$, while the order of the main
time exponent remains unchanged.

The presentation argument applies to the whole group $E(\mathbb F_p)$ for every
nonsingular elliptic curve over a prime field of characteristic greater than
three. It produces invariant factors, actual generators, and reusable
coordinates. These support point orders, arbitrary-base discrete logarithms,
cyclic-subgroup membership, and multigenerator representations. No factorization
of the group order is required. The same approach applies to
$\mathbb F_p^\times$.

The main components are:

1. **A one-step contraction tradeoff.** For fixed-polylogarithmic $m$,
   

   ```math
   \log_2 T=O\!\left(\frac bm+
   bm\sqrt{\frac{\log m}{\log b}}+
   \frac b{\sqrt{\log m}}+m^2\log b\right),\qquad
   S=2^{O(b/m)}\mathop{\mathrm{poly}}\nolimits(b).
   ```

2. **Universal short translation relations.** If
   $\pi:\mathbb Z^N\twoheadrightarrow G$, $\pi(e_j)=A_j$, and
   $\pi(\mathcal D)=G$, then
   

   ```math
   \ker\pi=\mathop{\mathrm{span}}\nolimits_{\mathbb Z}
   \{v-u-e_j:\ u,v\in\mathcal D,\ \pi(v)=\pi(u)+A_j\}.
   ```

3. **Sharp determinant compression.** For $D\ge0$ with every column summing to
   $w$ and $a>w$,
   

   ```math
   0<\det(aI-D)\le a^N-w^N.
   ```

   
   Smith-normal-form identities extend the compression and exact stopping
   certificate to composite moduli.

4. **Reusable preprocessing.** Once factor-base coordinates have been learned,
   each later coordinate query takes
   

   ```math
   D_m(b)=\mathop{\mathrm{poly}}\nolimits(b,m)\,
   2^{O(b/m+mb/\sqrt{\log b})}.
   ```

5. **Fixed-degree extensions.** The argument transfers to
   $\mathbb F_{p^r}^{\times}$ and $E(\mathbb F_{p^r})$ for fixed $r$, fixed
   products, and a stated class of groups with dense charts and sparse arithmetic
   encodings. The constants may depend on the fixed representation family.

### Two distinct preprocessing profiles

Both rows have preprocessing time $2^{O(b/\sqrt{\log\log b})}$. Each exponent
listed below denotes a bound of the form $2^{O(\text{exponent})}$.

| Profile | Parameter $m$ | Space exponent | Online-query exponent |
| --- | --- | --- | --- |
| Faster queries | $(\log b)^{1/4}$ | $b/(\log b)^{1/4}$ | $b/(\log b)^{1/4}$ |
| Smaller space | $\sqrt{\log b}/\log\log b$ | $b\log\log b/\sqrt{\log b}$ | $b/\log\log b$ |

The faster online-query bound is not claimed simultaneously with the
smaller-space bound. The asymptotic constants and thresholds do not imply
practical cryptanalytic performance.

## Reproduce the exact finite checks

Use Python 3.10 or later and the recorded SymPy version:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make verify
```

`make verify` reruns all seven exact cases and compares the resulting JSON with
the committed results. To inspect the complete output directly:

```sh
python scripts/verify_presentations.py
```

The cases are $C_2\times C_2$, $C_2\times C_4$, $C_3\times C_3$, $C_2^3$,
$C_4\times C_4$, $C_2\times C_6$, and $C_3\times C_6$. They check the recovered
invariant factors, the determinant and Smith formulas, index divisibility, and
the strict reduction after adding a missing relation. All arithmetic is exact.

## Build the manuscript

The committed PDF is ready to read. To rebuild it, install a normal pdfLaTeX
distribution with AMS packages, Latin Modern, `geometry`, `microtype`, `booktabs`,
`enumitem`, `xurl`, `fancyhdr`, and `hyperref`, then run:

```sh
make pdf
```

For a Debian/Ubuntu TeX Live installation, the relevant package sets are
`texlive-latex-base`, `texlive-latex-recommended`, `texlive-latex-extra`,
`texlive-fonts-recommended`, and `lmodern`.

## Sources and provenance

- Liu, Zhang, and Ren, *A Deterministic Subexponential-time Algorithm for the
  Discrete Logarithm Problem*, [IACR ePrint 2026/3020](https://eprint.iacr.org/2026/3020).
  The inspected source was the 24-page author-hosted manuscript dated
  **November 23, 2026**, linked from the
  [university announcement](https://bcds.zju.edu.cn/2026/1123/c84892a3230318/page.htm).
  Byte identity with the current ePrint PDF was not established.
- The [explicit contraction construction](https://github.com/openai/math/tree/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026),
  especially Appendix D and `quantitative-contraction.tex`.
- Related work is cited in the manuscript, including
  [Kaarelson's algorithm](https://github.com/kaarelkaarelson/fast-ecdlp) and the
  [Bochum work](https://github.com/bochum-crypto/subexponential-ecdl).

This repository contains the extension note and its supporting checks. The
external papers and contraction implementation are linked as dependencies.

## License

The MIT license in [LICENSE](LICENSE) applies to the verification scripts, build
configuration, and CI configuration. It does not apply to the manuscript, PDF,
or research notes. See the license file for its exact scope.

[November manuscript and reproduction files](research/early-termination/)

# Subquartic Membership Queries and One-Sided Certificates for Gaussian Convexity

Qian Peng and Peiwei Wu · v1.1.0 · December 29, 2026

[Paper](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Repository](https://github.com/zxcipo753/non-adaptive-polynomial-query-gaussian-convexity-testing) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25749997)

A query returns the membership bit of a chosen real point. The test distinguishes a convex set from a measurable set whose symmetric difference with every convex set has standard Gaussian measure at least $\varepsilon$. Write $\ell=\log(2n/\varepsilon)$ for $n\ge 1$ and $0<\varepsilon\le 1$.

| Test | Worst-case queries | Accept convex | Reject far | Budget |
| --- | --- | --- | --- | --- |
| Non-adaptive, two-sided | $O(n^{15/4}\varepsilon^{-16}\ell^7)$ | $\ge 0.99$ | $\ge 0.99$ | (46) |
| Adaptive, two-sided | $O(n^{7/2}\varepsilon^{-16}\ell^8)$ | $\ge 0.99$ | $\ge 0.99$ | (46) |
| Adaptive, one-sided | $O(n^{7/2}\varepsilon^{-16}\ell^{13})$ | $1$ | $\ge 0.99$ | (53) |

Algorithm 1 returns a certificate on every one-sided rejection. It identifies a negative query and at most $n+1$ positive queries, with nonnegative coefficients summing to one that reconstruct the negative point.

The tests assume exact continuous sampling and real arithmetic. Theorem 4 shows why simply rounding the queries cannot suffice. If all queries on the empty input lie almost surely in a common Gaussian null set, a compact far input gives exactly the same transcript law for any $0<\varepsilon<1/2$. This covers fixed decoders of finite point descriptions. The bounds concern membership calls, with no positive yes tolerance or claim of practical running time.

## Relation to the original article

The [original article, v1.0.0](https://doi.org/10.5281/zenodo.25749998), proved the non-adaptive two-sided bound $O(n^{84}\varepsilon^{-45}\ell^2)$. The common-source transport proof, polar inequality and excluded-scale construction are retained. The new arguments estimate whole Hessians at several precisions, pair ray observations, and convert excess variance or a missing positive endpoint into a search for a hull certificate.

## Reproduction

From the repository root, check the distributed files before rebuilding the PDF. A rebuild can change the PDF creation timestamp.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
tectonic main.tex
~~~

The checksum manifest covers the source, PDF, Python script, README and citation file. The script requires only the Python standard library (Python 3.8 or later). It checks selected identities, finite ray and hull examples, rounded budgets and exponent calculations with exact arithmetic. The transport argument, probabilistic guarantees and adaptive selection bounds are proved in the paper. The script does not simulate the full sampling budgets.

# Query Bounds for Gaussian Convexity Testing and an Exponential One-Sided Adaptivity Gap

Qian Peng and Peiwei Wu · December 29, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Exact checks](verify.py) · [Repository](https://github.com/zxcipo753/non-adaptive-polynomial-query-gaussian-convexity-testing) · [Archived manuscript and partial proofs](https://doi.org/10.5281/zenodo.25761664)

For each fixed $0<\varepsilon<1/2$, one-sided testing of Gaussian convexity has a polynomial adaptive query bound and an exponential non-adaptive lower bound. The gap holds even on compact inputs. With independent labeled Gaussian examples, the one-sided sample complexity is $\exp(\Theta_\varepsilon(n\log n))$.

## Which observations are available?

A membership query gives the exact label of a chosen point of $\mathbb R^n$. The input is pointwise convex or differs from every convex set on Gaussian mass at least $\varepsilon$. Private randomness allows continuous draws. There is no advice or label noise. A non-adaptive list is fixed before any answers. Reading a shorter prefix leaves every location fixed.

Theorems 1–3 count membership calls in the worst case over inputs and random seeds. They apply for $n\ge1$ and $0<\varepsilon\le1$ with success at least $0.99$ on each promised input. A one-sided tester accepts every convex input with probability one. Algorithm 1 returns a queried negative and a convex combination of at most $n+1$ queried positives equal to it on every rejection. Computing that combination can involve exhaustive local search. The bounds concern query complexity only.

## General bounds

Write $\ell=\log(2n/\varepsilon)$ and $a=\log(2/\varepsilon)$. The right column gives upper bounds in big-O notation. The lower bounds hold for every fixed $0<\varepsilon<1/2$ as $n$ grows, with success at least $2/3$ and worst-case expected cost on promised inputs.

| Error and access | Lower bound, also for compact inputs | Upper bound |
|---|---|---|
| Two-sided, non-adaptive | $\Omega_\varepsilon(n^2/\log^8 n)$ | $O(n^3\varepsilon^{-12}\ell^6a^5+n^{15/4}\varepsilon^{-21/2}\ell^5a^{9/2})$ |
| Two-sided, adaptive | $\Omega_\varepsilon(n/\log^4 n)$ | $O(n^3\varepsilon^{-11}\ell^7+n^{7/2}\varepsilon^{-8}\ell^5)$ |
| One-sided, non-adaptive | $\exp(\Omega_\varepsilon(n))$ | $\exp(O_\varepsilon(n\log n))$ |
| One-sided, adaptive | $\Omega_\varepsilon(n)$ | $O(n^3\varepsilon^{-11}\ell^{12}+n^{7/2}\varepsilon^{-8}\ell^{15/2})$ |

Theorem 5 gives the four membership lower bounds. The non-adaptive one-sided upper bound follows by querying independent samples as in [Chen, Freilich, Servedio and Sun, Theorem 2](https://arxiv.org/pdf/1706.09362). Theorem 24 proves a matching order in the exponent for that sample model. Every example counts there. Its lower bound uses independence of the sample directions, which a list of chosen queries need not satisfy.

For fixed proximity, the general two-sided exponents remain between $2$ and $15/4$ non-adaptively and between $1$ and $7/2$ adaptively, up to logarithms. The adaptive one-sided exponent also lies between $1$ and $7/2$. The fixed-proximity lower bounds do not determine the dependence on proximity.

## What the quadratic family settles

Theorem 7 uses a known vertical axis and $d=n-1$. For a real symmetric $d\times d$ matrix $A$ let

$$
E_A=\{(x,y): y\ge (x^\top A x-\mathrm{tr}\,A)/\sqrt d\},\qquad
\|A\|_{\mathrm F}\le K\sqrt d.
$$

For fixed $0<\varepsilon<1/2$, take $K=2048/(1/2-\varepsilon)$. All four lower bounds persist when the far side is restricted to this family. Two-sided tests need completeness only on convex family members. The one-sided tests retain perfect acceptance on all convex sets.

| Error | Non-adaptive upper bound | Adaptive upper bound |
|---|---|---|
| Two-sided | $O_\varepsilon(n^2)$ | $O_\varepsilon(n)$ |
| One-sided | $\exp(O_\varepsilon(n))$ | $O_\varepsilon(n)$ |

The norm cap has the necessary order as $\varepsilon$ tends to $1/2$. The two-sided query exponents match up to logarithms on this family. Cutting an epigraph off at a ball proves the separate compact lower bounds and generally destroys the epigraph promise.

## Guide to the proof

Sections 2–3 construct a positive matrix field from two transport maps with a common source. The resulting $L^2$ distance to convexity is bounded by the root mean square Frobenius norm of the negative Hessian. Sections 4–9 use this estimate to detect curvature at several precisions, compare paired rays and recover certificates. Section 10 shows why a common null set of possible query locations on the empty input prevents testing, even with adaptive queries.

Sections 11–14 compare quadratic epigraph distance with negative spectral energy, bound what linear measurements reveal and reduce an adaptive transcript to a principal block and the trace. Section 15 tests the quadratic family by threshold comparisons. Section 16 uses alternating shells for the sample lower bound.

## Reproducing the finite checks

Use Python 3.8 or later, with assertions enabled. The script needs only the standard library. The manuscript is a self-contained LaTeX file with an embedded bibliography. Run these commands from the source directory, with Tectonic available for the last command.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B -W error verify.py
SOURCE_DATE_EPOCH=1798502400 TZ=UTC tectonic -Z deterministic-mode main.tex
~~~

The checks cover finite algebraic identities, rounded query counts, comparisons of exponents, pilot thresholds, endpoint certificates, interpolation, grid searches, norm estimates and shell discrepancy. They do not execute the full randomized testers or establish their asymptotic guarantees.

## Scope of the archived Lean 4 proofs

The [Stage-1 archive](https://zenodo.org/records/25761664) is pinned to the earlier manuscript and verifier distributed with it. It proves three statements that remain unchanged here. Theorem 4 is the null-set obstruction, Lemma 18 gives existence of matched laws by a different interpolation, and Lemma 22 gives the block-and-trace simulation. The archive records partial results for eight other statements and no direct proof for twelve of the original twenty-three. Its scope file and hash checks refer to those original files.

In particular the archived schedules differ from the present ones. The full transport argument, the $L^2$ extension, the tester guarantees, the separation, the norm threshold and Theorem 24 are analytic. The archived dilation identity covers the shifted endpoints. The Gaussian likelihood bounds and the selection argument are proved in the manuscript.

## Title history

The earlier titles were [Non-Adaptive Polynomial-Query Testing of Exact Convexity Under the Standard Gaussian Measure](https://doi.org/10.5281/zenodo.25749998) and [Subquartic Membership Queries and One-Sided Certificates for Gaussian Convexity](https://doi.org/10.5281/zenodo.25752723).

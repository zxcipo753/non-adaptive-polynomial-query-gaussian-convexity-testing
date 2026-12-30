# Query Bounds for Gaussian Convexity Testing and an Exponential One-Sided Adaptivity Gap

Qian Peng and Peiwei Wu · December 29, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Exact checks](verify.py) · [Repository](https://github.com/zxcipo753/non-adaptive-polynomial-query-gaussian-convexity-testing) · [Published manuscript before this revision](https://doi.org/10.5281/zenodo.25777085) · [All archived versions](https://doi.org/10.5281/zenodo.25749997)

For each fixed $0<\varepsilon<1/2$, one-sided testing of Gaussian convexity has a polynomial adaptive query bound and an exponential non-adaptive lower bound. The gap holds even on compact inputs. The tests use paired ray measurements and a sharp inequality for convex approximation. With independent labeled Gaussian examples, radial far inputs and far inputs depending additionally on a single projection have different leading terms in the logarithm of the one-sided sample cost.

This source revision keeps the original title and date. It sharpens the Hessian inequality, uses a scalar variance test to reduce the cost of matrix estimation, gives polynomial local work for the three general membership tests in an exact real model and determines the leading sample exponents under two symmetry assumptions. The archived PDF linked above covers the preceding results. The present source package contains no PDF.

## Which observations are available?

A membership query gives the exact label of a chosen point of $\mathbb R^n$. The input is pointwise convex or differs from every convex set on Gaussian mass at least $\varepsilon$. Private randomness allows continuous draws. There is no advice or label noise. A non-adaptive list is fixed before any answers. Reading a shorter prefix leaves every location fixed.

Theorems 1–3 count membership calls in the worst case over inputs and random seeds. They apply for $n\ge1$ and $0<\varepsilon\le1$ with success at least $0.99$ on each promised input. A one-sided tester accepts every convex input with probability one. Algorithm 1 returns a queried negative and a convex combination of at most $n+1$ queried positives equal to it on every rejection. Section 7 reconstructs the weights by convex averaging and a covariance correction. Section 9 bounds local work by a polynomial in $n,1/\varepsilon$ when each real arithmetic operation, comparison, square root and independent scalar normal or uniform draw costs one unit. The samplers have attempt limits. There is no bound here for bit complexity or for finite-precision implementations. In particular Theorem 4 rules out every fixed finite-string point decoder on unrestricted measurable inputs.

## General bounds

Write $\ell=\log(2n/\varepsilon)$ and $a=\log(2/\varepsilon)$. The right column gives upper bounds in big-O notation. The lower bounds hold for every fixed $0<\varepsilon<1/2$ as $n$ grows, with success at least $2/3$ and worst-case expected cost on promised inputs.

| Error and access | Lower bound, also for compact inputs | Upper bound |
|---|---|---|
| Two-sided, non-adaptive | $\Omega_\varepsilon(n^2/\log^8 n)$ | $O(n^2\varepsilon^{-12}\ell^3a^8+n^{15/4}\varepsilon^{-21/2}\ell^{5/2}a^7)$ |
| Two-sided, adaptive | $\Omega_\varepsilon(n/\log^4 n)$ | $O(n^2\varepsilon^{-11}\ell^4a^3+n^{7/2}\varepsilon^{-8}\ell^3a^2)$ |
| One-sided, non-adaptive | $\exp(\Omega_\varepsilon(n))$ | $\exp((n\log n)/4+O_\varepsilon(n))$ |
| One-sided, adaptive | $\Omega_\varepsilon(n)$ | $O(n^2\varepsilon^{-11}\ell^5a^7+n^{7/2}\varepsilon^{-8}\ell^{9/2}a^3)$ |

Theorem 5 gives the four membership lower bounds. For the non-adaptive one-sided upper bound we can query independent Gaussian samples. In every dimension a separate gap argument gives $\Omega(1/\varepsilon)$ as $\varepsilon$ decreases to zero. On the line the interval hull test with $\lceil24/\varepsilon\rceil$ samples suffices.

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

## Independent labeled Gaussian samples

Theorem 24 counts every example, including discarded examples and prefixes before a stopping decision. For fixed $0<\varepsilon<1/2$, let $q$ be the optimal worst-case expected one-sided sample cost. With arbitrary measurable far inputs,

$$
\frac{3}{16}n\log n-O_\varepsilon(n)\le\log q\le\frac14 n\log n+O_\varepsilon(n).
$$

For fixed $r\ge1$, if the far inputs depend only on the radius and the projection onto an unknown $r$-dimensional subspace, then $\log q=(3/16)n\log n+O_{\varepsilon,r}(n)$. This includes arbitrary axially symmetric far inputs when $r=1$. For radial far inputs, $\log q=(n\log n)/6+O_\varepsilon(n)$. These bounds require perfect acceptance on all convex sets and also hold with both promises restricted to compact inputs. The upper bounds use fixed sample sizes. The lower bounds rely on independent directions and do not transfer to chosen queries. The earlier sample model and hull test are due to [Chen, Freilich, Servedio and Sun](https://doi.org/10.4230/LIPIcs.APPROX-RANDOM.2017.37).

## Guide to the proof

Sections 2–3 prove that the Gaussian $L^2$ distance to finite convex functions is at most $1/\sqrt2$ times the root mean square Frobenius norm of the negative Hessian. The factor is attained by $-x^2/2$ on the line. Two transport maps from one source give a positive matrix field. Both displacement and the relative Jacobian contribute to the sharp constant. The maps are used only in the analysis.

For the membership algorithms start with Table 2. Sections 4–7 explain the loss and curvature alternatives and how to recover a certificate. Section 8 gives the final two-sided procedures. A fixed threshold determines which centers require matrix estimates, so the non-adaptive test need not inspect answers to schedule its batches. Algorithm 1 in Section 9 assembles the one-sided procedure. Section 10 treats the obstruction to restricting query locations.

Sections 11–14 compare epigraph distance with negative spectral energy, bound what linear measurements reveal and simulate an adaptive transcript from a principal block and the trace. Section 15 tests the quadratic family by threshold comparisons. Section 16 treats independent samples. Its angular estimates distinguish alternating shells from sets with a smoothly varying transverse radius. For a fixed number of distinguished coordinates, averaging the interpolation weight yields enough candidate triples even for oscillatory labels. The hull test never needs to find the subspace. The sample constants in this argument are existential. A heat equation estimate bounds how much positive mass a sample hull misses. The ball example at the end of the section shows that the coefficient $1/4$ is sharp for uniform coverage of almost all positive mass. Its role in the testing bound is still unresolved.

## Reproducing the finite checks

Use Python 3.8 or later, with assertions enabled. The script needs only the standard library. The manuscript is a self-contained LaTeX file with an embedded bibliography. Run these commands from the source directory, with Tectonic available for the last command.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B -W error verify.py
SOURCE_DATE_EPOCH=1798502400 TZ=UTC tectonic -Z deterministic-mode main.tex
~~~

The checks cover finite algebraic identities, rounded query counts, exponent comparisons, pilot thresholds, weight recovery, interpolation, grid searches, shell discrepancy, angular exponents, triple mixtures, projected corrections and scalar inequalities in the heat argument. They do not execute the full randomized testers or establish the analytic or asymptotic claims.

For deterministic query caps at a given dimension and rational proximity use the last three entries of the tuple below in non-adaptive two-sided, adaptive two-sided and adaptive one-sided order. The first two entries refer to preliminary unpaired schedules.

~~~python
from fractions import Fraction
from verify import query_counts
counts = query_counts(100, Fraction(1, 10))
print(counts[2:])
~~~

These are conservative deterministic caps for the general algorithms. They are extremely large even at moderate dimension. They do not incorporate the separate one-dimensional shortcut.

## Scope of the archived Lean 4 proofs

The [Stage-1 archive](https://zenodo.org/records/25761664) is pinned to the earlier manuscript and verifier distributed with it. It proves three statements that remain unchanged here. Theorem 4 is the null-set obstruction, Lemma 18 gives existence of matched laws by a different interpolation, and Lemma 22 gives the block-and-trace simulation. The archive records partial results for eight other statements and no direct proof for twelve of the original twenty-three. Its scope file and hash checks refer to those original files.

In particular the archived schedules differ from the present ones. The full transport argument, the $L^2$ extension, the tester guarantees, the separation, the norm threshold, the sample bounds of Theorem 24 and the heat estimate of Lemma 25 are analytic. The archived dilation identity covers the shifted endpoints. The Gaussian likelihood bounds and the selection argument are proved in the manuscript.

## Title history

The earlier titles were [Non-Adaptive Polynomial-Query Testing of Exact Convexity Under the Standard Gaussian Measure](https://doi.org/10.5281/zenodo.25749998) and [Subquartic Membership Queries and One-Sided Certificates for Gaussian Convexity](https://doi.org/10.5281/zenodo.25752723).

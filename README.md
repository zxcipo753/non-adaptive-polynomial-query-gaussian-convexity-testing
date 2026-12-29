# Query Bounds for Gaussian Convexity Testing and an Exponential One-Sided Adaptivity Gap

Qian Peng and Peiwei Wu · v1.2.2 · December 29, 2026

[Paper](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Repository](https://github.com/zxcipo753/non-adaptive-polynomial-query-gaussian-convexity-testing) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25749997)

**Adaptivity gives an exponential advantage for one-sided Gaussian convexity testing.** For each fixed $0<\varepsilon<1/2$, an adaptive tester uses $O(n^{7/2}\varepsilon^{-16}\ell^{13})$ membership queries, where $\ell=\log(2n/\varepsilon)$. Any non-adaptive one-sided tester needs $\exp(\Omega_\varepsilon(n))$ queries. Corollary 6 follows from Theorems 3 and 5 and holds even if every input is compact.

A query at a chosen real point returns one membership bit. The input is convex or has Gaussian symmetric-difference distance at least $\varepsilon$ from every convex set. Each promised input must be classified correctly with probability at least $2/3$. One-sided tests accept every convex input with probability one. A non-adaptive list is fixed before the first answer, even if the tester stops early.

## General bounds

The lower bounds apply to worst-case expected cost on promised inputs. The upper bounds are worst-case budgets. Theorems 1–3 give the three polynomial upper bounds for $n\ge1$ and $0<\varepsilon\le1$. The lower bounds in Theorem 5 hold for every fixed $0<\varepsilon<1/2$ as $n$ grows.

| Error and query order | General lower bound, also for compact inputs | General upper bound | Upper bound source |
|---|---:|---:|---|
| Two-sided, non-adaptive | $\Omega_\varepsilon(n^2/\log^8 n)$ | $O(n^{15/4}\varepsilon^{-16}\ell^7)$ | Theorem 1, (46) |
| Two-sided, adaptive | $\Omega_\varepsilon(n/\log^4 n)$ | $O(n^{7/2}\varepsilon^{-16}\ell^8)$ | Theorem 2, (46) |
| One-sided, non-adaptive | $\exp(\Omega_\varepsilon(n))$ | $\exp(O_\varepsilon(n\log n))$ | [Chen, Freilich, Servedio and Sun, Theorem 2](https://arxiv.org/abs/1706.09362), using independent samples |
| One-sided, adaptive | $\Omega_\varepsilon(n)$ | $O(n^{7/2}\varepsilon^{-16}\ell^{13})$ | Theorem 3, (53) |

The general two-sided exponents remain open in $[2,15/4]$ and $[1,7/2]$, respectively, up to logarithms. The adaptive one-sided exponent remains in $[1,7/2]$. Whether adaptivity changes the general two-sided polynomial exponent is open.

Theorems 1–3 give success probability at least $0.99$ on each promised input. On every rejection Algorithm 1 identifies a queried negative point and at most $n+1$ queried positive points whose convex combination equals it. The model allows continuous sampling and exact arithmetic. Theorem 4 explains why confining the empty-input queries to a common Gaussian null set prevents testing, even against compact far inputs.

## Known-axis quadratic epigraphs

For $d=n-1$, the family in Theorem 7 consists of the sets

$$
E_A=\{(x,y)\in\mathbb R^d\times\mathbb R:y\ge (x^\top A x-\operatorname{tr}A)/\sqrt d\},
\qquad A=A^\top,\quad \lVert A\rVert_F\le K(\varepsilon)\sqrt d .
$$

The vertical axis is known. Two-sided tests need completeness only on convex family members. For the one-sided rows only the far side is restricted to the family, and perfect acceptance is required on every convex input.

| Error and query order | General lower bound, also for compact inputs | Upper bound for the indicated quadratic promise | What this settles |
|---|---:|---:|---|
| Two-sided, non-adaptive | $\Omega_\varepsilon(n^2/\log^8 n)$ | $O_\varepsilon(n^2)$ | Quadratic-family exponent 2 |
| Two-sided, adaptive | $\Omega_\varepsilon(n/\log^4 n)$ | $O_\varepsilon(n)$ | Quadratic-family exponent 1 |
| One-sided, non-adaptive | $\exp(\Omega_\varepsilon(n))$ | $\exp(O_\varepsilon(n))$ | Exponential order on the family |
| One-sided, adaptive | $\Omega_\varepsilon(n)$ | $O_\varepsilon(n)$ | Linear order on the family |

The last two columns apply only to this promise. The two-sided bounds still differ by logarithmic factors. Intersecting the hard examples with a ball proves the compact lower bounds. These intersections generally cease to be epigraphs.

## Reading the proofs

Sections 2–9 derive the general tests from a convex approximation inequality, paired observations of rays and an explicit search for certificates. Sections 11–14 compare quadratic epigraph distance with negative spectral energy, hide that energy from fixed linear measurements and simulate adaptive membership queries using a principal block and the trace. A separate pairwise identity constrains every possible one-sided certificate. Section 15 gives the quadratic algorithms, including a capped descent driven by threshold bits.

## Earlier titles

- [v1.0.0](https://doi.org/10.5281/zenodo.25749998) — *Non-Adaptive Polynomial-Query Testing of Exact Convexity Under the Standard Gaussian Measure*. This established a polynomial non-adaptive upper bound.
- [v1.1.0](https://doi.org/10.5281/zenodo.25752723) — *Subquartic Membership Queries and One-Sided Certificates for Gaussian Convexity*. This established the three general polynomial upper bounds and the null-set obstruction.

## Reproduction

Use Python 3.8 or later with assertions enabled. The script requires only the standard library. Check the distributed files before rebuilding. The command below fixes the build timestamp and uses Tectonic’s deterministic mode.

~~~sh
python3 -B verify.py
shasum -a 256 -c SHA256SUMS.txt
SOURCE_DATE_EPOCH=1798502400 TZ=UTC tectonic -Z deterministic-mode main.tex
~~~

The manifest covers the TeX, PDF, verifier, README and citation file. Section 16 describes the finite checks. They include general query budgets, both truncated-normal identities in (55) by exact polynomial differentiation and the even-moment recursion, interpolation, a finite adaptive orbit, hull examples, grid searches and descent constants. The transport, asymptotic and probabilistic arguments are proved analytically. The script does not execute the full sampling budgets or formally certify the theorems.

## Stage-1 Lean 4 companion

The companion `Gaussian-lean4-stage1-v122.tar.gz` proves 3 of the 23 numbered results in full. Theorem 4 gives the null-set obstruction, Lemma 18 constructs the matched laws, and Lemma 22 simulates a deterministic tree from the principal block and trace. Theorems 1, 2, 3, 5, 7 and 11 and Lemmas 16 and 17 have partial proofs. The remaining 12 results are open in Lean.

For (35), `driftShift` gives the corrected translation $(1-1/\sigma)c$. Lean covers the dilation of both endpoints and the shift bound. The Gaussian likelihood and expectation estimates, the full tester guarantees and the exponential separation remain unproved in Lean. The companion’s `SCOPE.md` records the hypotheses and gaps for each result.

Place the archive alongside this paper’s files. To check the archived evidence using Python 3, XZ Utils and a SHA-256 utility, run the following commands from that directory.

~~~sh
mkdir Gaussian-stage1 && tar -xzf Gaussian-lean4-stage1-v122.tar.gz -C Gaussian-stage1
cd Gaussian-stage1
shasum -a 256 -c SHA256SUMS
python3 -B -W error validate.py ..
~~~

Validation checks the reference hashes, export, archived logs and statement index and reruns the finite Python checks. It needs about 400 MB of temporary space. The two kernel replays are documented in the companion.

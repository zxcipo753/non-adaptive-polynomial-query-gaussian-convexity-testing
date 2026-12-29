# Non-Adaptive Polynomial-Query Testing of Exact Convexity Under the Standard Gaussian Measure

Qian Peng and Peiwei Wu · v1.0.0 · December 29, 2026

[Paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Repository](https://github.com/zxcipo753/non-adaptive-polynomial-query-gaussian-convexity-testing)

For a measurable set in $\mathbb{R}^n$, the standard, two-sided tester accepts exact convexity with probability at least $0.96$ and rejects Gaussian symmetric-difference distance at least $\varepsilon$ from every convex set with probability at least $0.965$. It makes at most $O(n^{84}\varepsilon^{-45}\log^2(2n/\varepsilon))$ non-adaptive membership queries.

The model allows queries at arbitrary real points with exact continuous sampling and real arithmetic. The result gives no positive yes tolerance or finite-precision rounding guarantee. For fixed proximity the query count is polynomial in dimension. The bound is impractical even in small dimensions, and the optimal rate is open.

## Reproduction

From the repository root, run the following commands to check the distributed files, replay the finite checks with Python 3 and rebuild the paper with Tectonic, respectively.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B verify.py
tectonic main.tex
~~~

The checksums cover the published PDF and four source and metadata files. A new PDF build can have a different creation timestamp.

The script uses only the Python standard library. It checks kernel moments, Gaussian scaling signs, a prescribed matrix pairing on a square, a grid of threshold cases, selected polynomial parameter inequalities, sample budgets on 54 parameter pairs and the query exponents. The transport and convex approximation results and the probabilistic analysis are proved in the paper. The script does not run the full tester.

#!/usr/bin/env python3
"""Exact finite checks for Gaussian convexity testing, Python 3.8+.

Run with assertions enabled. The script is self-contained and uses only
integers and fractions. The analytic and asymptotic proofs are in the paper.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, comb, factorial, isqrt, prod

if not __debug__:
    raise SystemExit("Assertions must be enabled.")


# General testing algorithms and their query budgets.
def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def ceil_log2(x):
    x = F(x)
    check(x >= 1, ("binary length input", x))
    k = max(0, x.numerator.bit_length() - x.denominator.bit_length())
    k += (2**k < x)
    check(2**k >= x and (k == 0 or 2**(k-1) < x), "binary length")
    return k


def ceil_log2_sqrt(x):
    k = (ceil_log2(x) + 1)//2
    check(4**k >= x and (k == 0 or 4**(k-1) < x), "root binary length")
    return k


def ceil_root(x, degree):
    check(x > 0 and degree in (2, 4), "radicand and degree")
    r = isqrt(int(x))
    if degree == 4:
        r = isqrt(r)
    r += (r**degree < x)
    check((r-1)**degree < x <= r**degree, "exact root ceiling")
    return r


def ceil_cube_root(x):
    """Least integer whose cube is at least a positive rational."""
    a = ceil(x)
    check(a > 0, "cube root")
    z = 1 << ((a.bit_length()+2)//3)
    while True:
        y = (2*z+a//(z*z))//3
        if y >= z:
            break
        z = y
    z += (z**3 < a)
    check((z-1)**3 < x <= z**3, "exact cube ceiling")
    return z


def normal(k):
    if k < 0 or k % 2:
        return 0
    return prod(range(1, k, 2))


def transport_check():
    # Full Gaussian dilation control for the first variation.
    # Source = N(0,r^2), X=p/r, Y=(1+t*h)X.
    count = 0
    for r, delta, t in product((F(1, 3), F(3, 8), F(9, 10)),
                               (F(1, 4), F(2, 3)), (F(1, 13), F(1, 3))):
        h = delta*(1/r-r)
        check(h > 0 and -h/(r*delta)-1 == -1/r**2, "source score")
        for i in range(2, 25, 2):
            first_order = h*i*normal(i)
            field = (delta/r)*i*(i-1)*normal(i-2)
            moment_term = -delta*r*i*normal(i)
            difference = ((1+t*h)**i-1)*normal(i)/t
            check(first_order == field+moment_term <= difference, "score correction")
            count += 1
    print("Transport sign controls:", count)


def midpoint_check():
    # Congruence by J^(-1/2) can be checked without irrational entries:
    # the relative change is similar to J^(-1)(Y-X).
    def det(a):
        return a[0][0]*a[1][1]-a[0][1]*a[1][0]

    mats = [((a, b), (b, d)) for a, b, d in
            product(range(1, 5), range(-2, 3), range(1, 5)) if a*d > b*b]
    for x, y in product(mats, repeat=2):
        j = [[F(x[r][c]+y[r][c], 2) for c in range(2)] for r in range(2)]
        diff = tuple(sub(a, b) for a, b in zip(y, x))
        inv = [[j[1][1], -j[0][1]], [-j[1][0], j[0][0]]]
        w = [[sum(inv[r][k]*diff[k][c] for k in range(2))/det(j)
              for c in range(2)] for r in range(2)]
        w2 = [[sum(w[r][k]*w[k][c] for k in range(2))
               for c in range(2)] for r in range(2)]
        assert tr(w2) >= 0 and tr(diff) == fro(j, w)
        assert tr(diff)**2 <= fro(j, j)*tr(w2)
        assert det(x)*det(y) == det(j)**2*(1-tr(w2)/4+det(w2)/16)
    assert F(normal(4)-normal(2)**2, 4) == F(1, 2)
    print("Midpoint determinant, trace pairing and quadratic equality case passed")


def score_check():
    # Compare the matrix estimator with actual mixed partials of a smoothed
    # monomial.  Work at nonzero centers, with nonsymmetric coordinates.
    total = 0
    for s in (F(2, 3), F(1, 11)):
        def moment(x, k, l):
            return sum(comb(k, j)*x**(k-j)*s**j*normal(j+l)
                       for j in range(k+1))
        x, y = F(-5, 7), F(4, 9)
        for a, b in product(range(10), repeat=2):
            for i, j in ((2, 0), (0, 2), (1, 1)):
                obs = moment(x, a, i)*moment(y, b, j)
                if i != j:
                    obs -= moment(x, a, 0)*moment(y, b, 0)
                value = (prod(range(a-i+1, a+1))*prod(range(b-j+1, b+1))
                         * moment(x, a-i, 0)*moment(y, b-j, 0))
                check(obs == s*s*value, ("Gaussian score", a, b, i, j))
                total += 1
    print("Simultaneous Hessian identities:", total)


def segment_check():
    # Represent even integrals by triples of coefficients of 1,
    # Pr(|G|<=1), and phi(1).  Compute inner and outer integrals separately.
    def sub(u, v):
        return tuple(a-b for a, b in zip(u, v))

    def truncated(k, inside):
        if k % 2:
            return (0, 0, 0)
        v = (0, 1, 0) if inside else (1, -1, 0)
        for j in range(2, k+1, 2):
            v = tuple((j-1)*a for a in v[:2]) + ((j-1)*v[2]+(-2 if inside else 2),)
        return v

    for k in range(41):
        inner = sub(truncated(k, True), truncated(k+2, True))
        outer = sub(truncated(k+2, False), truncated(k, False))
        if k == 0:
            check(inner == outer == (0, 0, 2), "common normalization")
        check(sub(inner, outer) == (normal(k)-normal(k+2), 0, 0),
              ("signed density", k))
    for i, o in product(range(-8, 9), range(10, 28)):
        t, u = F(i, 9), F(o, 9)
        w = (1+t/u)/2
        check(0 < w < 1 and w*u+(1-w)*(-u) == t, "point on segment")
        check(w+(1-t/u)/2 == 1, "reflected pair cancels odd term")
    print("Signed Gaussian segment law: 41 moments and 306 segment identities")


def brackets_check():
    # All seven interior labels for dyadic depth 3.  The input may have
    # arbitrary radial reversals.  The initial upper endpoint is positive.
    branches = set()
    nonmonotone = 0
    for mask in product((0, 1), repeat=7):
        labels = (None,) + mask + (1,)
        lo, hi = 0, 8
        for _ in range(3):
            m = (lo+hi)//2
            if labels[m]:
                hi = m
            else:
                lo = m
        check(hi-lo == 1 and labels[hi] == 1 and (lo == 0 or labels[lo] == 0),
              ("bracket", mask))
        branches.add((lo, hi))
        nonmonotone += tuple(sorted(mask)) != mask
    check(len(branches) == 8 and nonmonotone == 120, "tree coverage")

    # Units with normalized radial factor 1.  The test is invariant under
    # rescaling all three displacements by the common sqrt(n).
    c = (F(1, 7), F(-4, 5))
    u, v, y = (3, 0), (0, 4), (F(3, 2), 2)
    detections = 0
    for left, right, inner in product(sorted(branches), repeat=3):
        a, b, h = F(3*left[1]), F(4*right[1]), F(5, 2)*inner[0]
        if h <= (a+b)/2:
            continue
        w1, w2 = a/(2*h), b/(2*h)
        w0 = 1-w1-w2
        check(min(w0, w1, w2) > 0, "positive barycentric weights")
        for j in range(2):
            recovered = w0*c[j]+w1*(c[j]+u[j]/a)+w2*(c[j]+v[j]/b)
            check(recovered == c[j]+y[j]/h, "negative in positive hull")
        detections += 1
    check(detections > 0, "certificate replay was empty")
    print("Radial trees: 128 patterns,", nonmonotone, "nonmonotone,", detections,
          "strict hull certificates")


def search_check():
    # At t=1 the uniquely most negative estimated direction can be flat.
    truth = [F(0)]+[F(-1, 12)]*48
    estimate = [F(-1, 8)]+truth[1:]
    check(sum((a-b)**2 for a, b in zip(truth, estimate)) == F(1, 8)**2,
          "Frobenius perturbation")
    check(sum(min(a, 0)**2 for a in estimate) >= F(1, 4), "flag")
    check(truth[estimate.index(min(estimate))] == 0 and min(truth) <= F(-1, 4*7),
          "need basis guarantee")
    # Exact off-diagonal energy decrease for a rational Jacobi rotation.
    matrix = ((1, 12, -2), (12, 8, 5), (-2, 5, 10))
    rotation = ((F(3, 5), F(-4, 5), 0), (F(4, 5), F(3, 5), 0), (0, 0, 1))
    indices = range(3)
    rotated = [[sum(rotation[a][i]*matrix[a][b]*rotation[b][j]
                    for a, b in product(indices, repeat=2))
                for j in indices] for i in indices]

    def off(m):
        return sum(m[i][j]**2 for i, j in product(indices, repeat=2) if i != j)
    check(rotated[0][1] == 0 and off(matrix)-off(rotated) == 2*12**2, "rotation")
    check(F(9, 256) < F(1, 16), "block failure")
    check(516*257*(2**14+4) <= 2**32 and 516*F(16, 3) < 3000, "budget factors")
    for i in range(2049):
        h = F(i, 16)
        captured = sum(F(4**j, 4) for j in range(9) if F(2**j, 2) <= h)
        check(h**2 <= F(1, 4)+4*captured, "dyadic layers")
    check(512*(1-F(1, 4))/4 == 96, "joint miss exponent")
    for j in range(1, 13):
        p = F(1, 4**j)
        check(p*4**j == 1 and p*512*4**j == 512, "rare large signal")
    print("Basis counterexample, Jacobi energy and multiscale amplification passed")


def endpoint_check():
    # Rational two-coordinate plane of a high-dimensional model.
    # Choose lambda and displacement such that alpha is rational.
    for lam, sign1, sign2 in product((F(1), F(5, 4), F(2)), (-1, 1), (-1, 1)):
        root_n, root_L, root_lam, p = 2**12, 7, 5, 2**25
        check(p*root_n**2 == 2**(root_L**2), "ambient dimension")
        c = (F(sign1*3*root_lam), F(0))
        z = (c[0], F(root_n, 2))
        m, rho = 512*p*root_L*root_lam, F(1, 1024*root_L)
        w = (c[0], F(root_n, m))
        a = (rho*z[0]/lam, rho*z[1]/lam + sign2*2*root_lam)
        alpha = 2*lam/(m*rho)
        y = tuple((w[i]-alpha*a[i])/(1-alpha) for i in range(2))
        check(0 < alpha < F(1, 2), "mixture coefficient")
        check(sum((u-v)**2 for u, v in zip(y, c)) <= F(128, p)**2,
              "correction point is in anchor ball")
        check(tuple((1-alpha)*y[i]+alpha*a[i] for i in range(2)) == w, "endpoint hull")
    check(2**16//8 > 1001 and (F(1, 4)-F(1, 128))**2*1024**2/32 > 1001, "exceptional endpoint exponents")
    check(F(1, 3)-F(9, 50) > F(1, 8), "lower norm tail with log(2)>=2/3")
    check(2*6**2 < 10**2, "density transfer")
    print("Biased endpoint representation and selection bounds passed")


def pairing_check():
    # Shared uniform scale for nested intervals.  Also check the bit
    # identity on a nonmonotone control, where nesting can fail.
    for a, b in product(range(33), repeat=2):
        intervals = [(i < a, i < b) for i in range(32)]
        check(sum((y-z)**2 for y, z in intervals) == abs(a-b), "common scale")
    zigzag = [(i % 2, 1-i % 2) for i in range(32)]
    check(sum((y-z)**2 for y, z in zigzag) == 32 and
          sum(y-z for y, z in zigzag) == 0, "nesting depends on convexity")
    # A four-state toy centered score with nonmonotone bit patterns.
    scores = (-3, -1, 0, 4)
    bits = ((0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1))
    paired = [(bits[i][a]-bits[j][a])*scores[i]
              for i, j, a in product(range(4), range(4), range(3))]
    check(sum(paired) == 4*sum(s*sum(row) for s, row in zip(scores, bits)),
          "centering the matrix observation")
    check(F(25*3, 1024) < F(1, 4) and 25*F(4, 1024)**2 < F(1, 4),
          "good-anchor variance constants")
    # Primitive increments for equally spaced Gaussian probability strips.
    for k in range(1, 41):
        primitive = [F(j % 2, 2*k) for j in range(2*k+1)]
        check(max(primitive[j]-primitive[i] for j in range(2*k+1)
                  for i in range(j+1)) == F(1, 2*k), "strip discrepancy")
    # A shared scale must be conditioned upon before taking the variance.
    second = F(sum((bits[i][a]-bits[j][a])**2 for i, j, a in
                   product(range(4), range(4), range(3))), 2*4*4*3)
    means = [F(sum(row[a] for row in bits), 4) for a in range(3)]
    assert second == sum(z*(1-z) for z in means)/3
    assert F(sum(paired), 48)**2 <= second*F(sum(t*t for t in scores), 4)
    print("Shared-scale cancellation, conditional variance and finite-point obstruction passed")


def heat_check():
    # Expand P_(S-t)[(P_t f)^2] in t for f(y)=y^k, S=s^2.
    # The second expansion replaces each smoothed monomial by its
    # spatial derivative. Check the polynomial derivative coefficientwise.
    S, x = F(5, 7), F(-4, 7)

    def expand(k, derivative):
        terms = []
        for j in range(0, k+1, 2):
            c = comb(k, j)*normal(j)
            if derivative:
                c *= k-j
            if c:
                terms.append((j//2, k-j-derivative, c))
        out = [F(0)]*(k+1)
        for (a, u, e), (b, v, f) in product(terms, repeat=2):
            h = u+v
            for j in range(0, h+1, 2):
                factor = e*f*comb(h, j)*normal(j)*x**(h-j)
                for i in range(j//2+1):
                    out[a+b+i] += factor*comb(j//2, i)*S**(j//2-i)*(-1)**i
        return out

    def evaluate(p, t):
        return sum(c*t**i for i, c in enumerate(p))

    def moment(k):
        return sum(comb(k, j)*x**(k-j)*normal(j)*S**(j//2) for j in range(0, k+1, 2))

    for k in range(13):
        val, energy = expand(k, 0), expand(k, 1)
        check([i*val[i] for i in range(1, k+1)]+[0] == [-w for w in energy],
              ("heat derivative", k))
        check(val[0] == moment(2*k) and evaluate(val, S) == moment(k)**2,
              ("heat endpoints", k))
        for stop in (S/2, S/6, S/100):
            residual = moment(2*k)-evaluate(val, stop)
            integral = sum(c*(S**(i+1)-stop**(i+1))/(i+1) for i, c in enumerate(energy))
            check(min(residual, integral) >= 0 and
                  residual+integral == moment(2*k)-moment(k)**2, "variance split")
    # Rayleigh moments of odd degree, divided by sqrt(2*pi).
    odd = F(1, 2)
    for k in range(1, 32, 2):
        check(2*odd == normal(k+1), ("gradient density", k))
        odd *= k+2
    # Relative to the anchor, use a rational correction in its unit ball.
    for a, b, x1, x2 in product(range(1, 8), range(1, 8), range(-3, 4), range(-3, 4)):
        if a <= b or x1*x1+x2*x2 >= (a-b)**2:
            continue
        for y, delta in zip((F(1, 5), F(-3, 7)), (x1, x2)):
            upper, shift, weight = y/b, F(delta, a-b), F(b, a)
            check(weight*upper+(1-weight)*shift == (y+delta)/a, "pair certificate")
    check((F(1, 8)+F(1, 4))**2/F(1, 2)**2 == F(9, 16), "direction weights")
    check(2**16//4096 == 16 and 16*3 == 48 and 64//4 == 16, "variance amplification")
    print("Heat derivative, 39 variance splits, gradient sampling and pair hull passed")


def query_counts(n, eps):
    # Keep squares of all parameters involving square roots.  The T-power
    # checks below use upper bounds to avoid very large denominators.
    e = min(eps, F(1, 2))
    p = F(2**16)/e
    t = n*p
    log = ceil_log2(t)
    lam = ceil_log2(p)
    check(log <= n*lam, "conditioning radius")
    radius2 = 16*n*lam
    m2 = 1/(p*p*n*lam)
    smooth2, w2 = m2/p**2, m2/p
    check(lam <= log <= lam+ceil_log2(n), "logarithmic scales")
    check(smooth2 >= t**-6 and 64*m2 < 1, "margin")
    check(1/t**3+e/2+2*w2/m2 < e, "distance implication")
    check(98/p < e/32 and e/4-96/p > e/8 and e*p/16 == 4096, "loss margins")
    q0 = e/4
    check(2*F(lam, lam-1)+F(lam, (lam-1)**2) <= 3, "translation cost")
    check(q0/(2*exp_upper(3)) >= 1/p, "anchor measure")
    check((t**2-1)**2 >= 64*radius2*(p/128)**2, "net cardinality base")
    check(2**16*log/((512*p)**2*log*lam) <= (128/p)**2, "small ambient radius")

    def search(ratio2, repeats=1):
        k = ceil_log2_sqrt(4*ratio2)
        centers, cost = 0, 0
        for j in range(k+1):
            a = F(4**j, 4)
            num = ceil(512*repeats*a)
            blocks = ceil(2**14*ratio2/a)
            centers += num
            cost += (256*log+1)*num*blocks
        check(centers <= 3000*repeats*ratio2, "center total")
        check(cost <= 2**32*log*repeats*(k+1)*ratio2, "probe total")
        return k, centers, cost

    def routine(b2, d2):
        return (256*log+1)*ceil(256*b2/d2)

    def paired_schedule(mean2, full2, q, inv_beta_q, repeats):
        # mean2 = (E0/W)^2 and full2 = (B/W)^2. Compare threshold
        # squares to beta by raising both positive sides to the q-th power.
        check(full2 == 4*n**2*mean2 and 1 <= inv_beta_q <= n**(2*q),
              "matrix-to-mean ratio and pilot floor")
        k = ceil_log2_sqrt(4*mean2)
        n_pil = n_mat = 0
        for j in range(k+1):
            a = F(4**j, 4)
            num = ceil(512*repeats*a)
            inv_level = min(inv_beta_q, (4*mean2/a)**q)
            check(1 <= inv_level <= inv_beta_q, "pilot range")
            batch = ceil_root(2**(11*q)*inv_level, q)
            check(batch*(256*log+1) <= t**6, "pilot cap")
            n_pil += batch*num
            if a**q*inv_beta_q < mean2**q:
                check(inv_level == inv_beta_q, "low levels use base precision")
                # Bp^2/B^2 = min(1/4, 16*beta). Take the q-th
                # power first to keep the final ceiling exact.
                factor_q = min(F(1, 4)**q, F(16**q)/inv_beta_q)
                check((full2/mean2)**q*factor_q >= 1, "paired RMS majorizes mean")
                n_mat += num*ceil_root((2**14*full2/a)**q*factor_q, q)
            else:
                check((mean2/(2*a))**q < inv_level, "passing pilot excludes flag")
        check(n_pil <= 516*4*(2**11+1)*repeats*(k+1)*mean2, "dyadic pilots")
        check(n_mat**q*inv_beta_q <= (2**25*repeats*(k+1)*16*full2)**q,
              "matrix batches")
        return 2*(256*log+1)*(n_pil+n_mat)

    # Two-sided pilot and matrix counts. The q-th power of beta is rational.
    mass = routine(1, (e/8)**2)
    paired_counts = []
    for q, c, repeats in ((4, lam, lam), (2, 2, 1)):
        cap2 = c**2*p**2*log
        inv_s4 = c**2*p**2*lam/smooth2
        ratio2 = 16*n**2*cap2*inv_s4/w2
        check(ratio2 == 16*n**4*p**11*c**4*log*lam**3 <= t**20, "bounded ratio")
        check(4*(n*n+n)*inv_s4 <= t**24, "tail amplification")
        k, count, cost = search(ratio2, repeats)
        check(k+1 <= 12*log and count <= t**23 and cost <= t**27, "bounded search caps")
        loss = routine(1, (e/32)**2)*(1+routine(cap2, m2*(e/64)**2))
        if q == 4:
            hc, anchors = 0, ceil(10*p)
            calls1 = mass+anchors*(cost+loss)
            check(anchors <= t**2 and calls1 < t**40, "unpaired shared bits")
        else:
            kc = ceil(n*p**2/q0)
            hc, anchors = ceil(4*kc/q0), 1
            check(n/(kc*q0) <= p**-2 and 4*kc <= hc*q0, "empirical anchor")
        ratio0 = 4*cap2*inv_s4/w2
        k0, count0, _ = search(ratio0, repeats)
        check(ratio0 == 4*n**2*p**11*c**4*log*lam**3 and count0 <= count, "mean envelope")
        depth = 1 if q == 4 else ceil_log2_sqrt(cap2*t**500)
        check(depth <= 254*log, "raw tree depth")
        inv_beta_q = min(n**(2*q), log**2*inv_s4)
        qp = paired_schedule(ratio0, ratio2, q, inv_beta_q, repeats)
        total = hc+depth*(mass+anchors*(loss+qp))
        check(total < t**45, "complete paired count")
        paired_counts.append(total)

    # Homogeneous bisection with a separate proximity logarithm.
    cap2 = (512*p)**2*log*lam
    v2 = 256*cap2*lam
    inv_s4 = 1024*lam*v2/smooth2
    d2 = w2/(256*n*inv_s4)
    ratio2 = 16*n**2*v2*inv_s4/w2
    check(ratio2 == 2**66*n**4*p**11*log**2*lam**7 <= t**30, "homogeneous ratio")
    check(0 < d2/v2 <= (e/16)**2 and d2 <= smooth2, "detection probability")
    depth = ceil_log2_sqrt(4096*cap2*lam/d2)
    check(depth <= 20*log and cap2/4**depth <= d2/(4096*lam), "bisection")
    trials = ceil_cube_root(16**3*(v2/d2)**2)
    check(v2/d2 == 16*ratio2/n and trials <= ceil(256*ratio2/n) <= t**32,
          "directional trials")
    k, count, cost = search(ratio2)
    check(k+1 <= 17*log and count <= t**33 and cost <= t**37, "homogeneous list caps")
    sample0 = ceil(512*radius2*(p/128)**2*n*log)
    floor_mass = e**2/8
    sample1 = ceil(2**13*n/floor_mass)
    check(sample0 >= 16 and sample1 >= 16, "positive count tails")
    check(n/(sample1*floor_mass) <= F(1, 8192), "new mean")
    h0, h1 = ceil(8*sample0/e), ceil(4*sample1/floor_mass)
    check(h1*floor_mass >= 4*sample1, "fresh sample count")
    calls2 = h0+1+h1+trials+(depth+1)*(cost+(4+3*n)*trials)
    check(calls2 <= t**50, "unpaired certificate count")
    # Both members of each scalar and matrix pair are charged.
    inv_beta2 = min(n**4, lam**4*inv_s4)
    qp = paired_schedule(ratio2/(4*n**2), ratio2, 2, inv_beta2, 1)
    jr = ceil(2**16*inv_beta2)
    jg = ceil_root((2**12*log)**2*inv_beta2, 2)
    jd = ceil_root((2**14*log)**2*inv_beta2, 2)
    gc = (256*log+1)*ceil_root((2**24*log*n)**2*inv_beta2, 2)
    dg = 2*jr+jg*gc+2*jd
    check(qp <= t**41 and dg <= t**15 and jg*jd <= t**20, "adaptive list caps")
    check(192*trials+jg < t**40 and F(1024, 3) > 240,
          "capped primitive samplers")
    # Square twice to compare a^2/16 against two squared terms with beta.
    # It is sufficient for each of the two terms in the scale estimate to be <= a/8.
    # s^4=1/inv_s4, delta^2<=d^2/(4096*Lambda).
    a4 = v2**2/(256**2*log**2*inv_beta2)
    check(4**4/(inv_s4*(128/p)**4) <= a4/8**4 and
          (400*d2/4096)**2 <= a4/8**4, "high variance scale comparison")
    improved = (h0+1+h1+trials
                +(depth+1)*(qp+100*trials+dg))
    check(improved < t**50, "one-sided improved count")
    return calls1, calls2, *paired_counts, improved


def constants_check():
    check(2*F(8+3, 64) <= F(1, 2), "directional rounding")
    check(F(2+3, 64) < 1 and F(1+4*3, 32) <= 1, "drift versus rounding")
    check(F(3, 64) < F(1, 16) and F(1, 32)+F(1, 16) < F(1, 8), "loss estimator")
    check(F(1, 4)+F(1, 8) < F(1, 2) < 1-F(1, 8), "mass cutoff")
    check(F(1, 2**17)+F(2+3, 1024) < F(1, 128), "mean gauge")
    check((1024*(F(1, 8)-F(1, 128)))**2/8 >= 1000, "gauge deviation")
    check(F(1, 2)+F(1, 4) < 1, "clipped tail threshold")
    check(F(48, 128) <= F(1, 2), "anchor ball pays for correction")
    check(F(8, 2**17) < F(1, 2), "alpha")
    check(2**16//(4*16) == 1024 and 2**16//(2*16) == 16*128, "supports")
    check(4*F(3, 4)**2/2 >= 1, "positive count Chernoff")
    check(F(32, 1024**2) < F(1, 128)**2 and exp_upper(F(1, 8)) < 2,
          "square-root log probability bound")
    check(64-2-2 >= 40, "net union")
    check(max(41,33+15)+3-1000 < -401 and 33+32+5-500 < -401, "adaptive union")
    # Use euler's number >2 and T>=2^17.
    t = F(2**17)
    estimation = 2*t**-216
    convex_error = estimation+F(1, 2**12)+64*t**(23-470+6)
    far_error = estimation+max(11*t**-95, F(1, 2**96))
    one_error = (F(3, 2**16)+t**-40+F(1, 2**96)+t**(33-256)
                 +t**-400+F(1, 8192))
    improved_error = one_error+t**-200+F(2, 2**16)+F(9, 16)**32+t**-223+t**-246
    check(max(convex_error, far_error, one_error, improved_error) < F(1, 100), "error union")
    print("Margin, drift, net, conditional estimates and error unions passed")


def exponent_check():
    # Powers of n, P, L, Lambda. Compute both branches of each maximum.
    def mul(*terms):
        return tuple(sum(col) for col in zip(*terms))

    def power(x, k):
        return tuple(v*k for v in x)

    n, p, log, lam = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    unit = power(n, 0)
    root_l, root_n = power(log, F(1, 2)), power(n, F(1, 2))
    root_a = power(lam, F(1, 2))
    inv_m = mul(p, root_n, root_a)
    inv_smooth = mul(inv_m, p)
    inv_w = mul(inv_m, power(p, F(1, 2)))

    def paired(v, smoothing, repeats, anchors, tree, denom, increment):
        inv_s2 = mul(smoothing, inv_smooth)
        envelope2 = power(mul(v, inv_s2, inv_w), 2)
        pilot = mul(log, log, repeats, envelope2)
        matrix = mul(pilot, n, n)
        check(pilot == mul(matrix, power(n, -2)), "level-dependent pilot")
        beta = power(mul(inv_s2, denom), -increment)
        return [mul(anchors, tree, matrix, term) for term in (power(n, -2), beta)]

    cap = mul(p, root_l)
    bits = paired(mul(lam, cap), mul(lam, p, root_a), lam, p, unit, log, F(1, 2))
    raw = paired(cap, mul(p, root_a), unit, unit, log, log, 1)
    v = mul(p, root_l, lam)
    hom = paired(v, mul(v, root_a), unit, unit, log, power(lam, 2), 1)
    inv_d = mul(v, root_a, inv_smooth, inv_w, root_n)
    trials = power(mul(v, inv_d), F(4, 3))
    check(trials == (2, F(22, 3), F(4, 3), F(14, 3)), "segment budget")
    check(bits == [(2, 12, 3, 8), (F(15, 4), F(21, 2), F(5, 2), 7)], "shared bits")
    check(raw == [(2, 11, 4, 3), (F(7, 2), 8, 3, 2)], "raw trees")
    check(hom == [(2, 11, 5, 7), (F(7, 2), 8, F(9, 2), 3)], "homogeneous trees")
    inv_beta_bound = mul(v, root_a, inv_smooth, power(lam, 2))
    check(mul(n, power(log, 3), power(inv_beta_bound, 2)) == (2, 6, 4, 8),
          "single variance branch")

    def simplify(rows):
        a, b = rows
        check(a[0]+F(1, 2) <= b[0] and a[1] >= b[1] and a[2] >= b[2] and
              a[3]+a[2]-b[2] >= b[3], "log absorption")
        return b[0], a[1], b[2], a[3]+a[2]-b[2]

    rates = list(map(simplify, (bits, raw, hom)))
    check(rates == [(F(15, 4), 12, F(5, 2), F(17, 2)), (F(7, 2), 11, 3, 4),
                    (F(7, 2), 11, F(9, 2), F(15, 2))], "simplified rates")
    print("Two branches and simplified exponents in n, inverse accuracy and the two logs:")
    for rows, rate in zip((bits, raw, hom), rates):
        print("  ", " + ".join(", ".join(map(str, row)) for row in rows),
              "->", ", ".join(map(str, rate)))


def pilot_and_shells():
    check(4**2*2 <= 6**2 and 1+6 == 7, "pilot second moment")
    check(8*F(3, 2)+F(5, 4) <= 16 and 2+1 <= 4, "unconditional paired cap")
    check(8**8*2 <= 9**8 and normal(16) == 2027025 < 7**8, "paired fourth moment")
    # exp(1) > sum_{k=0}^5 1/k! and exp(3/4) > 2.
    low_e = sum(F(1, factorial(k)) for k in range(6))
    check(F(32, 9)**2/low_e**2 < F(7, 4) and
          1+F(3, 4)+F(9, 32) > 2, "Gaussian tail constants")
    check(2*7**2+81*F(7, 4) < 16**2, "variance-dependent RMS")
    check(3/low_e**6 < F(1, 100), "three groups on the line")
    for cells in range(3, 21):
        for gap in range(1, cells-1):
            # Quantile cells with one missing interior cell. The best
            # contiguous interval has error exactly one cell.
            error = min(sum((i != gap) != (l <= i < r) for i in range(cells))
                        for l in range(cells+1) for r in range(l, cells+1))
            assert error == 1
    check(F(16*7, 2**11) < F(1, 16), "relative block failure")
    for j in range(129):
        ratio = F(j, 32)
        tol = max(1, ratio)/4
        check(ratio > F(1, 4) or ratio+tol <= F(1, 2), "low pilot")
        check(ratio <= 1 or ratio-tol > F(1, 2), "high pilot")
    for k in range(1, 65):
        signs = [-1, 1]*k
        # A linear objective in the two fractional ends is maximal at endpoints.
        gain = max(sum(signs[i:j]) for i in range(2*k+1) for j in range(i, 2*k+1))
        check(gain == 1 and F(k-gain, 2*k) == F(1, 2)-F(1, 2*k), "radial shells")
    print("Relative pilot decisions and alternating-shell discrepancy passed")


def angular_check():
    # With delta = n^(-1/6), the remaining powers in the union bound
    # after accounting for k+1 sample indices are delta^(-3k-1).
    for n in (8, 100, 10000):
        for k in (1, 2, n, n+1):
            assert -n*(k+1)+(k-1)*(n-1)+2*(n-1)-2*k == -3*k-1
    # Extremal radii and rational unit vectors on a plane.
    for root6, c, h in product((64, 256, 1024), (2, 5), (F(1, 4), F(1, 2))):
        delta = F(1, root6)
        r, big_r = root6**3-c, root6**3+c
        inner = r*(1-delta**2)
        lam = h*delta/16
        assert r-4*c/delta**2 >= F(root6**3, 2)
        assert big_r-inner <= 2/delta and lam*inner >= h/(32*delta**2)
        assert (lam*inner-h/2)**2+4*root6**6*(h*delta**2/64)**2 <= (lam*inner)**2
        u = (F(1), F(0))
        t = h*delta**2/128
        v = ((1-t*t)/(1+t*t), 2*t/(1+t*t))
        dist2 = sum((x-y)**2 for x, y in zip(u, v))
        assert dot(v, v) == 1 and dist2 <= (h*delta**2/64)**2
        for a, b in ((r, r+h), (big_r-h, big_r), (r, big_r)):
            residual = [a*x-(1-lam)*b*y for x, y in zip(u, v)]
            assert dot(residual, residual) == (lam*b-(b-a))**2+(1-lam)*a*b*dist2
            assert dot(residual, residual) <= (lam*inner)**2
    print("Angular powers and radial hull containment examples passed")


def axial_check():
    # Put m = r^16. Use symmetric transverse directions so the
    # interpolated direction is exactly horizontal.
    for r, c, h in product((16, 64, 256), (1, 4), (F(1, 8), F(1, 32))):
        m, root = r**16, r**8
        sigma, tau = h/(8*r**4), h/(64*r**5)
        inner = (root-c)*(1-F(1, r**6))
        lam = h/(16*r**2)
        d = sigma/4
        x, y = (1-d*d)/(1+d*d), 2*d/(1+d*d)
        assert x*x+y*y == 1 and 2*y <= sigma
        a = root-h
        b = root*x
        assert b >= a+h/2 and b-inner <= 2*r**2
        assert lam*inner >= h*r**6/32 and 0 <= lam*b-(b-a) <= lam*inner-h/4
        assert (lam*inner-h/4)**2+4*m*tau**2 <= (lam*inner)**2
        e = tau/2
        neg = (a*(1-e*e)/(1+e*e), a*2*e/(1+e*e))
        assert (neg[0]-(1-lam)*b)**2+neg[1]**2 <= (lam*inner)**2
        for s in (h/2, F(1, 2), 1-h/2):
            # One fixed positive and a fresh position in its cap.
            f = (1-s+s*x, s*y)
            assert dot(f, f) == 1-s*(1-s)*((1-x)**2+y**2)
            assert 2*tau/(s*(1-2*sigma)) <= 8*tau/h
        assert 3*3*m-(4+5)*(m-1) == 9
        assert 2*3*m-4*(m-1) == 2*m+4
        for dim in (1, 2, 7):
            z0 = tuple(F(i-2, 10) for i in range(dim))
            direction = tuple(F((-1)**i, dim) for i in range(dim))
            zt = tuple(x+lam*y for x, y in zip(z0, direction))
            zs = tuple((x-(1-lam)*y)/lam for x, y in zip(z0, zt))
            assert sum((x-y)**2 for x, y in zip(zs, z0)) <= 1
            assert tuple((1-lam)*x+lam*y for x, y in zip(zt, zs)) == z0
    print("Transverse three-point mixture, projected correction and overlap exponents passed")


def passive_check():
    # Verify the two-neighbour calculation by the pairwise variance
    # formula, using f(z) = z^2, for which Taylor's bound is exact.
    for mass in (2, 10, 10000):
        z, w = (-2, 0, 3), [F(mass-1, mass), F(1, 3*mass), F(2, 3*mass)]
        mu = dot(z, w)
        gap = dot([s*s for s in z], w)-mu**2
        assert gap == sum(w[i]*w[j]*(z[i]-z[j])**2
                          for i in range(3) for j in range(i))
        for j in range(3):
            shifted = sum(a*(s-z[j])**2 for s, a in zip(z, w))
            assert gap <= shifted <= 36*(1-w[j])
    for m in (16, 256, 1000000):
        for k in (2, 3, m, m+2):
            # Exponents measured in units of 1/16.
            decay = (m-1)*(4+3*(k-2)+5)
            assert 3*m*(k+1)+5*k-decay == 8*k+3
    # Scalar inequalities in the return estimate and the second batch.
    for p in (F(1, 2000), F(1, 32), F(1, 3), F(99, 100)):
        a = p*p/16
        b = a*a/16
        assert (p-a)**2-a >= p*p/2
        assert p*p/2-2*a == 3*p*p/8
        energy = (3*p*p/8-a)*b*b/2
        j = 16//(p*p*b*b)+1
        assert energy >= p*p*b*b/8 and j*energy > 2
        eta = a*a/64
        assert (a*a/8-b)/2-eta >= eta
        assert eta**2-1/(2/eta)**2 >= eta**2/2
    assert F(1, 8)+F(1, 24) < F(1, 3)
    print("Section variance, angular exponents and heat return constants passed")


def hull_recovery_check():
    # The stated step is rational in dimension one. Test extreme targets
    # and the affine correction, allowing repeated and asymmetric points.
    r, radius = F(1), F(8)
    for points in ((-6, -5, -5, 4, 7), (-8, 8), (-7, -6, 1, 2, 6)):
        k = len(points)
        c = F(sum(points), k)
        variance = sum((x-c)**2 for x in points)/k
        assert min(points) <= c-4*r and max(points) >= c+4*r
        steps = ceil(16*(radius/r)**2*ceil_log2(4*k*radius/r))
        for h in (-r, F(-1, 3), F(0), F(4, 5), r):
            p = c
            weights = [F(1, k)]*k
            for _ in range(steps):
                u = c+2*h-p
                if abs(u) <= r*r/(2*k*radius):
                    break
                j = max(range(k), key=lambda i: points[i]*u)
                theta = F(1)
                while theta > r*abs(u)/(4*radius**2):
                    theta /= 2
                assert theta > r*abs(u)/(8*radius**2)
                weights = [z*(1-theta) for z in weights]
                weights[j] += theta
                p = (1-theta)*p+theta*points[j]
                assert (c+2*h-p)**2 <= (1-r*r/(8*radius**2))*u*u
            u = c+2*h-p
            assert abs(u) <= r*r/(2*k*radius) and dot(points, weights) == p
            adjusted = [(1+(x-c)*u/variance)/k for x in points]
            mixture = [(a+b)/2 for a, b in zip(weights, adjusted)]
            assert min(adjusted) >= 0 and sum(mixture) == 1
            assert dot(points, mixture) == c+h
            # Eliminate a dependence on three points, including repeats.
            while sum(z > 0 for z in mixture) > 2:
                i, j, l = [a for a, z in enumerate(mixture) if z > 0][:3]
                d = [0]*k
                d[i], d[j], d[l] = points[j]-points[l], points[l]-points[i], points[i]-points[j]
                if not any(d):
                    d[i], d[j] = 1, -1
                step = min(z/t for z, t in zip(mixture, d) if t > 0)
                mixture = [z-step*t for z, t in zip(mixture, d)]
                assert min(mixture) >= 0 and sum(mixture) == 1
                assert dot(points, mixture) == c+h
    # On a bad seed a correct affine identity can have negative weights.
    points = (-F(1, 128), F(1, 128))
    u = F(3, 128)
    assert u <= r*r/(4*radius)
    adjusted = [(1+x*u/points[1]**2)/2 for x in points]
    mixture = [(F(1, 2)+a)/2 for a in adjusted]
    assert adjusted == [-1, 2] and mixture == [-F(1, 4), F(5, 4)]
    assert dot(points, mixture) == u/2 and sum(mixture) == 1 and min(mixture) < 0
    # An oblique covariance in two dimensions, tested off its eigenaxes.
    points = ((-4, -2), (4, 2), (0, 4), (0, -4))
    for i, j in product(range(-2, 3), repeat=2):
        u = (F(i, 256), F(j, 256))
        z = ((10*u[0]-4*u[1])/64, (-4*u[0]+8*u[1])/64)
        w = [(1+dot(x, z))/4 for x in points]
        assert min(w) >= 0 and sum(w) == 1
        assert tuple(dot(row, w) for row in zip(*points)) == u
    print("Greedy hull contraction and exact affine correction passed")


def general_tests():
    transport_check()
    midpoint_check()
    hull_recovery_check()
    angular_check()
    passive_check()
    axial_check()
    score_check()
    segment_check()
    brackets_check()
    search_check()
    endpoint_check()
    pairing_check()
    pilot_and_shells()
    heat_check()
    constants_check()
    dimensions = (1, 2, 3, 13, 1024, 2**16-1, 2**16, 2**19, 2**22, 10**8, 2**48, 2**160, 2**256)
    epsilons = (F(1), F(1, 2), F(2, 5), F(1, 100), F(13, 10007), F(1, 10**8))
    counts = [query_counts(n, e) for n, e in product(dimensions, epsilons)]
    print("Exact ceiling budgets passed on", len(counts), "parameter pairs")
    print("At n=1 and epsilon=1/2, budget digit counts:", *(len(str(a)) for a in counts[1]))
    exponent_check()


def truncated_normal_check():
    """Verify the two conditional moments symbolically, after multiplying by p_a.

    A coefficient list is in increasing powers. For a polynomial P, the
    derivative of P(u) phi(u) has coefficient polynomial P' - uP.
    Integrating this derivative over [-a,a] contributes
    (P(a)-P(-a)) phi(a), since phi is even. The remaining constant
    contributes that constant times p_a. No cutoff is discretized.
    """
    # target, untruncated mean, primitive multiplier P, boundary polynomial
    for target, mean, P, boundary in (
        ((0, 0, 1), 1, (0, -1), (0, -2)),
        ((1, 0, -2, 0, 1), 2, (0, -1, 0, -1), (0, -2, 0, -2)),
    ):
        poly = [mean] + [0]*len(P)
        for power, coeff in enumerate(P):
            if power:
                poly[power-1] += power*coeff
            poly[power+1] -= coeff
        assert tuple(poly) == target
        jump = tuple((1-(-1)**j)*c for j, c in enumerate(P))
        assert jump == boundary and all(c <= 0 for c in jump)
        # Independent integration by parts on even monomials:
        # I_j=(j-1) I_{j-2}-2 a^{j-1} phi(a), I_0=p_a.
        mass, edge = 1, [0]*len(P)
        total_mass, total_edge = target[0], [0]*len(P)
        for j in range(2, len(target), 2):
            mass *= j-1
            edge = [(j-1)*c for c in edge]
            edge[j-1] -= 2
            total_mass += target[j]*mass
            total_edge = [s+target[j]*c for s, c in zip(total_edge, edge)]
        assert (total_mass, tuple(total_edge)) == (mean, boundary)
    # A pointwise bound by 2 would fail even for u^2 < 3.
    u = F(5, 3)
    assert u*u < 3 and (u*u-1)**2 == F(256, 81) > 2
    print("PASS  both truncated-normal IBP identities for symbolic a > 0")


def extended_hull_check():
    # A planar illustration of the fresh-mean identity alone. The anchor
    # ball hypothesis is tested separately in hull_recovery_check.
    # In the first two coordinates, start with vertices c +/- 2r e_i.
    # The new positive mean allows a point outside their vertical support.
    p, root_n, root_L, root_lam = 2**25, 2**28, 9, 5
    r = F(128, p)
    m, rho = 512*p*root_L*root_lam, F(1, 1024*root_L)
    assert p*root_n**2 == 2**(root_L**2)
    for sx, sy in product((-1, 1), repeat=2):
        c = (F(sx*3*root_lam), F(0))
        z = (c[0], F(root_n, 2))
        w = (c[0], F(root_n, m))
        assert (w[1]-c[1])/r == F(4096, 45) > 2
        mean = (rho*z[0], rho*z[1]+sy*root_lam)
        alpha = 2/(m*rho)
        residual = tuple((a-alpha*b)/(1-alpha)-h for a,b,h in zip(w, mean, c))
        assert 0 < alpha < 1 and sum(x*x for x in residual) <= r*r
        weights = [abs(x)/(2*r) for x in residual]
        spare = 1-sum(weights)
        assert spare >= 0
        vertices = [(c[0]+2*r*i, c[1]+2*r*j) for i,j in
                    ((1,0),(-1,0),(0,1),(0,-1))]
        mix = [spare/4]*4
        for i, x in enumerate(residual):
            mix[2*i+int(x < 0)] += weights[i]
        assert sum(mix) == 1 and min(mix) >= 0
        assert tuple((1-alpha)*sum(x*y for x,y in zip(mix,row))+alpha*b
                     for row,b in zip(zip(*vertices),mean)) == w
    print("PASS  four endpoint mixtures outside the initial hull")


# Lower bounds and the algorithms for quadratic epigraphs.
def exp_upper(x):
    """Rational upper bound from 40 terms and a geometric remainder."""
    x = F(x)
    n = 40
    assert 0 <= x < n
    return (sum(x**j / factorial(j) for j in range(n))
            + x**n / factorial(n) / (1 - x/(n+1)))


def constants():
    # Normal density lower bounds using pi < 22/7, then the exact event budget.
    assert 2*F(22, 7)*exp_upper(F(1, 144)) < F(8, 3)**2
    assert 2*F(22, 7)*exp_upper(16) < 2**28
    assert F(1, 2)/8**2 >= F(1, 12)**2
    assert F(2, 12)*F(3, 8) == F(1, 16)
    assert F(7, 12*16*9) - F(2, 32)/(6-F(1, 64))**2 >= F(1, 512)
    assert 1 + 2*exp_upper(6) < 2**10
    assert F(1, 512*16*2**14*2**10) == F(1, 2**37)
    # Uniform interpolation estimates.
    assert exp_upper(2) < 8
    assert F(8, 5)*exp_upper(F(2, 3)) < 4
    assert F(2, 3)*exp_upper(2) < 6
    assert 1+1+4+6+F(4, 3) <= 16
    assert 1+F(4, 16)+F(6, 4)+F(4, 3) <= 16
    assert 120*16 <= 2048
    # chi-square tails: exp(1-r+1/16) r <= 1 for r = (3/4)^2, (5/4)^2.
    for r in (F(9,16), F(25,16)):
        w = 1-r+F(1,16)
        if w >= 0:
            assert r*exp_upper(w) < 1
        else:
            assert r < 1-w+w**2/2
    assert 17 < 2**128 and 9 < 2**8
    assert F(5,4)/(1-F(1,8)) <= 2 and F(3,4)-F(2,8) == F(1,2)
    correction = F(128*8,4096)
    assert correction == F(1,4)
    assert 16+8+correction+F(128*4*8,64) < 128
    assert 16-8-correction > 0
    assert 16+8+correction-F(128,4) <= -4
    assert 2*4096**2 == 2**25
    assert F(1,2**37*32)**2 * F(1,2**25) > F(1,2**55)**2
    assert F(5,4)**3 * F(3,4) == F(375,256) > 1
    # Contraction threshold. Work with powers of k separately from constants.
    atom_power = 2
    product_power = 2*atom_power
    cutoff_power = product_power
    sketch_power = 2*cutoff_power
    assert (cutoff_power, sketch_power) == (4,8)
    b0 = F(1,64*128**2)
    c = b0**2/64
    assert 2*c <= (b0/4)**2
    assert 2 * 128**2 * b0 == F(1,32)
    assert 2*exp_upper(F(2,32**2)) < 3
    for k in (1,2,5,16,41,93,128,1024):
        d = 2**256
        b = d*b0/(k**cutoff_power)
        assert 2*(k**2)**2*128**2*b/d == F(1,32)
        assert 2*c*d**2/k**sketch_power <= (b/4)**2
        if k > 1:
            assert 2*(k**2)**2*128**2*(d*b0/k**2)/d > F(1,32)
    print("PASS  distance, matrix promise, moment and projection constants")


def coefficients(k):
    nodes = [F(-1), F(0), F(1,4), F(1,2)] + [F(i*i) for i in range(1,k+1)]
    deriv = {x: prod(x-u for u in nodes if u != x) for x in nodes}
    w = {x: deriv[0]/deriv[x] for x in nodes}
    assert w[0] == 1 and w[-1] <= -F(1,120)
    for i,x in enumerate(nodes):
        assert w[x]*(-1)**(i+1) > 0
    for i in range(1,k+1):
        ratio = F(2*factorial(k)**2, factorial(k-i)*factorial(k+i))
        t = i*i
        assert abs(w[t]) == ratio / ((1+t)*(4*t-1)*(2*t-1))
        assert abs(w[t]) <= F(2,3*i**6)
    s = sum(y for y in w.values() if y > 0)
    assert 1 <= s <= 16 and sum(abs(y)*x*x for x,y in w.items()) <= 16
    u = {x:y/s for x,y in w.items() if y > 0}
    v = {x:-y/s for x,y in w.items() if y < 0}
    assert min(u) == 0 and min(v) == -1 and v[-1] >= F(1,2048)
    assert sum(u.values()) == sum(v.values()) == 1
    return {x:y/s for x,y in w.items()}


def moments():
    for k in list(range(1,17)) + [24,32,48,64,96,128]:
        signed = coefficients(k)
        terms = signed.copy()
        for _ in range(k+3):
            assert sum(terms.values()) == 0
            terms = {x:x*y for x,y in terms.items()}
        assert sum(terms.values()) != 0
    # Direct double integration of the Taylor coefficients in the likelihood identity.
    for k in (1,3,8):
        s = coefficients(k)
        for J in (F(-3,7), F(2,9)):
            for j in range(k+4):
                val = sum(u*v*(a*b*J)**j for a,u in s.items() for b,v in s.items())
                assert (val == 0) == (j <= k+2)
    print("PASS  22 exact interpolation pairs through k=128 and Taylor cancellation")


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mv(A,x):
    return tuple(dot(row,x) for row in A)


def quad(A,x):
    return dot(x,mv(A,x))


def tr(A):
    return sum(row[i] for i,row in enumerate(A))


def fro(A,B):
    return sum(dot(a,b) for a,b in zip(A,B))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def centered(x):
    return tuple(tuple(a*b-int(i==j) for j,b in enumerate(x)) for i,a in enumerate(x))


def gaussian_fourth_rule(d):
    # Masses at 0, +/-1, +/-2 match the normal through degree five.
    rule = ((0,F(1,2)),(1,F(1,6)),(-1,F(1,6)),(2,F(1,12)),(-2,F(1,12)))
    for row in product(rule,repeat=d):
        yield tuple(x for x,p in row), prod(p for x,p in row)


def gaussian_identities():
    A = ((1,-2,3),(-2,-1,2),(3,2,-4))
    C = ((3,0,1),(0,2,-1),(1,-1,2))
    # Orthogonal projection onto a two-dimensional non-coordinate span.
    U = ((1,1,0),(1,-1,0),(0,0,0))
    V = ((1,0,2),(0,1,1),(2,1,3))
    assert fro(U,V) == 0
    def project(T):
        u,v = F(fro(T,U),fro(U,U)),F(fro(T,V),fro(V,V))
        return tuple(tuple(u*a+v*b for a,b in zip(x,y)) for x,y in zip(U,V))
    E = [[F(0)]*3 for i in range(3)]
    var = energy = g4 = F(0)
    x = (3,-4,2)
    y = mv(A,x)
    gmean = [F(0)]*3
    samples = list(gaussian_fourth_rule(3))
    for z,p in samples:
        T = centered(z)
        Fz = quad(A,z)-tr(A)
        assert Fz == fro(A,T)
        var += p*Fz**2
        R = project(T)
        energy += p*fro(R,R)
        for h in ((1,-2,1),(-1,0,3),(2,4,-3)):
            assert fro(R,project(centered(h))) == quad(R,h)-tr(R)
        Cz = mv(C,z)
        g4 += p*dot(z,y)**2*dot(Cz,Cz)
        for i in range(3):
            gmean[i] += p*dot(z,y)*z[i]
            for j in range(3):
                E[i][j] += p*Fz*T[i][j]/2
    assert tuple(map(tuple,E)) == A and var == 2*fro(A,A)
    assert energy == 4 and tuple(gmean) == y
    assert g4 == fro(C,C)*dot(y,y) + 2*dot(mv(C,y),mv(C,y))
    # Rational test of the midpoint formula for a negative block with B=I_4/2.
    # Use G=sqrt(2) h so that B^(1/2)G=h. A has negative part I_4/2.
    for h in product(range(-1,2),repeat=4):
        X = (1,3,-2,-4)
        Q = F(dot(h,h),2)
        L = F(dot(X,h),2)
        for sign in (-1,1):
            w = tuple(a+sign*F(b,2) for a,b in zip(X,h))
            assert -F(1,2)*(dot(w,w)-dot(X,X)) == -Q/4-sign*L
    print("PASS  Gaussian fourth moments, projection identity and midpoint expansion")


def paths_and_hulls():
    A = ((1,2,-1,0),(2,-3,1,2),(-1,1,2,1),(0,2,1,-1))
    # Only three coordinate axes on each path, chosen and signed adaptively.
    # A finite signed-permutation orbit is invariant under all path maps here.
    def transcript(B, simulated):
        basis = []
        start,sgn = 2,-1
        out = []
        for t in range(3):
            basis.append((start,sgn))
            coords = [(1 if (t+j)%2 else -1) for j in range(t)] + [2]
            x = [0]*4
            if simulated:
                x[:len(coords)] = coords
            else:
                for (i,s),v in zip(basis,coords):
                    x[i] = s*v
            bit = int(quad(B,x)-tr(B) <= (t-1)*2)
            out.append(bit)
            free = [i for i in range(4) if i not in dict(basis)]
            start,sgn = free[-1 if bit else 0], 1 if bit else -1
        return tuple(out)
    actual,simulated = Counter(),Counter()
    for perm in permutations(range(4)):
        for signs in product((-1,1),repeat=4):
            B = [[A[i][j]*s*t for j,t in zip(perm,signs)] for i,s in zip(perm,signs)]
            actual[transcript(B,False)] += 1
            simulated[transcript(B,True)] += 1
    assert actual == simulated and len(actual) >= 4
    pts = ((1,0,1,2),(0,1,0,1),(-2,3,2,1),(1,-2,0,2))
    for w in product(range(5),repeat=4):
        if not sum(w):
            continue
        lam = [F(t,sum(w)) for t in w]
        mean = tuple(dot(lam,r) for r in zip(*pts))
        lhs = sum(p*quad(A,x) for p,x in zip(lam,pts))-quad(A,mean)
        rhs = sum(lam[i]*lam[j]*quad(A,sub(pts[i],pts[j]))
                  for i in range(4) for j in range(i))
        assert lhs == rhs
    print("PASS  adaptive transcript counts on 384 matrices and 624 convex combinations")


def grid_read(value, ref, shift, delta):
    """Only the inner comparison consumes a membership bit."""
    calls = 0
    def at(i):
        nonlocal calls
        calls += 1
        return value <= shift+delta*i
    j = (ref-shift+delta/2)//delta
    step = 1
    if at(j):
        hi = j
        while at(j-step):
            hi = j-step
            step *= 2
        lo = j-step
    else:
        lo = j
        while not at(j+step):
            lo = j+step
            step *= 2
        hi = j+step
    # The last doubling distance is 2^j. Check the index bound and
    # then the combined count with the actual number of bisections.
    jlast = step.bit_length()-1
    assert step == 2**jlast and calls == jlast+2
    assert jlast <= ceil_log2(abs(value-ref)/delta+2)
    while hi-lo > 1:
        m = (lo+hi)//2
        if at(m):
            hi = m
        else:
            lo = m
    assert calls <= 2*jlast+2
    assert shift+lo*delta < value <= shift+hi*delta
    assert 2**calls <= 2**8*(1+abs(value-ref)/delta)**2
    assert delta <= 1 and calls <= 8+2*ceil_log2(1/delta)+3*abs(value-ref)
    return shift+lo*delta+delta/2


def grid_and_steps():
    count = 0
    for delta in (F(1,3),F(1,2**23)):
        for ref in (F(-3),F(0),F(7,13)):
            for a in list(range(-15,16)) + [2**45,-2**65]:
                v = F(a,7)
                # Integrate over the shift exactly. The rounded value is affine
                # between consecutive breakpoints, so midpoint integration is exact.
                cuts = sorted({F(0),v % delta,delta})
                avg = F(0)
                for l,h in zip(cuts,cuts[1:]):
                    est = grid_read(v,ref,(l+h)/2,delta)
                    assert abs(est-v) <= delta/2
                    avg += (h-l)*est
                    count += 1
                assert avg == delta*v
                assert grid_read(v,ref,v % delta,delta) == v-delta/2
    # Verify the descent inequalities as scalar quadratic forms on (b,e).
    # D/eta = -2 b (b+e) + eta*a*(b+e)^2. Test both a endpoints.
    eta = F(1,2**32)
    for step in (F(0),eta,F(1,8)):
        for a in (-2,2):
            u,v,w = -2+step*a, -1+step*a, step*a
            for r,s,t in ((-1-u,-v,3-w),(4-u,-v,4-w),(4+u,v,4+w)):
                assert min(r,t) >= 0 and r*t >= s*s
    # Matrix update and inverse drift, d=4.
    lam = (-F(1,2),F(1,4),-F(3,4),F(1))
    x = tuple(map(F,(3,-2,1,5)))
    for h in product((-1,0,1),repeat=4):
        g = tuple(F(t,2) for t in h)
        b = sum(l*z*u for l,z,u in zip(lam,x,g))
        a = sum(l*u*u for l,u in zip(lam,g))
        f = lambda z: sum(l*(y*y-1) for l,y in zip(lam,z))
        delta = F(1,13)
        fp = grid_read(f(tuple(z+u for z,u in zip(x,g))),f(x),F(1,71),delta)
        fm = grid_read(f(sub(x,g)),f(x),F(1,67),delta)
        bhat = (fp-fm)/4
        assert abs(bhat-b) <= delta
        x1 = tuple(z-eta*bhat*u for z,u in zip(x,g))
        assert f(x1)-f(x) == -2*eta*b*bhat+eta**2*a*bhat**2
        for l,z,z1,u in zip(lam,x,x1,g):
            c = max(F(0),-l)
            R = 1+eta*c/4
            assert c*z1/R-c*z == -eta*c*(bhat*u-l*z/4)/R
    print("PASS  grid comparisons, %d exact shift integrals on pieces, drift and steps" % count)


def budgets():
    eta,H = F(1,2**32),2**14
    assert F(65,4096) <= F(1,32)
    assert 3+F(3,32) <= 8
    assert exp_upper(1)*64**2 < 1+H
    assert 16*eta*(24*H+F(1,32)) < F(1,256)
    assert F(1,12)-F(1,64)-F(1,256) > F(1,24)
    assert F(23,24)**50 < F(1,3)
    assert (F(7,10)-F(1,4))**2 > F(1,8) and F(7,10)**2 < F(1,2)
    # D=N+S0+d+1, delta <= 1. Center errors <= 2D, side errors
    # before the last step <= 8D. The last two logarithmic searches
    # cost <= 16+4*(5+2D+ceil(log2(1/delta))). Threshold and witness calls <= 4D.
    assert 4*eta <= 1
    assert 24+3*(2+8)+16+4*(5+2)+4 <= 200 and 6+4 <= 200
    for d in (1,8,257,10**9,2**80):
        for e in (F(1),F(1,3),F(1,2**55),F(1,10**30)):
            rho = e**2
            delta = e/(64*128)
            assert delta**2 == rho/(4096*H)
            N = -((-64*H*d)//(eta*rho))
            S0 = 8*d/eta
            assert N*delta**2 <= d/(32*eta)
            assert 3*d/eta+3*N*delta**2 <= S0
            assert N*rho/8 >= H*S0
            D = N+S0+d+1
            errors = d+N*delta+4*eta*(S0+N*delta**2)+8*N+2*S0
            precision = ceil_log2(1/delta)
            assert 1+27*D**2/delta <= 32*D**2*2**precision
            bound = (24+6*precision)*(N+1)+3*errors+16+4*(5+2*D+precision)+N+4
            assert bound <= 200*D*(1+precision)
            assert 2+24*D**2+delta <= 27*D**2
            # Non-adaptive negative direction condition, at the boundary.
            assert -8*e*d+e*d <= -e*(8*d+e*d)/2
            assert -e*F(1,2)*16*d/e+d <= -2*d
    print("PASS  stopping probabilities, amplification, overshoot and deterministic budgets")


def cap_check():
    # Rotation between independent Gaussian inputs. Expand the normalized fourth
    # moment in an eigenbasis, and compare the two descriptions of the path.
    m4 = sum(comb(4, i)*(-1)**(4-i)*normal(2*i) for i in range(5))
    assert m4 == 60
    for b in ((F(1), F(0)), (F(3,5), F(-4,5)), (F(-5,13), F(12,13))):
        assert dot(b,b) == 1
        assert m4*sum(t**4 for t in b)+24*prod(b)**2 == 12+48*sum(t**4 for t in b)
        def height(x):
            return sum(t*(z*z-1) for t,z in zip(b,x))
        for x1,x2,g1,g2 in product((-2,0,1), repeat=4):
            x,g = (x1,x2),(g1,g2)
            z = sum(t*i*j for t,i,j in zip(b,x,g))
            for c,s in ((F(3,5),F(4,5)), (F(12,13),F(5,13))):
                assert height(tuple(c*i+s*j for i,j in zip(x,g))) == (
                    c*c*height(x)+s*s*height(g)+2*c*s*z)
    assert F(2**3,60)/4/2 == F(1,60)
    assert F(1,3600)-F(5,256**2) > F(1,7200)
    assert 2*256+2*256 == 1024
    # Two-sided and one-sided normalizations, with t=(Delta/1024)^3.
    assert F(80000*256,1024**3) < F(1,16) and F(3,16) < F(1,2)
    assert 8*256 == 2048 and 128*16**2 <= 256**2
    for gap in (F(1,2),F(1,10),F(1,2**20)):
        t = (gap/1024)**3
        assert 0 < t < F(1,1024)
        for zeta2, rank, norm2 in (((gap*t/256)**2,t*t/128,64*t*t),
                                    ((gap/256)**2*t,t/2,4*t)):
            assert zeta2/rank <= (gap/16)**2
            assert norm2/zeta2 <= (2048/gap)**2
    print("PASS  rotation identity, fourth moment and quadratic norm scales")


def all_distances():
    # Monotone parameter bounds, 0 < t <= t0.  Use 1+x <= exp(x).
    t0 = F(1,1024)
    assert 2*(1+t0)*exp_upper(2*t0) <= 8
    assert exp_upper(2*t0**2/(1-t0**2))/(1-t0**2) <= 2
    assert exp_upper(2*t0/(1-t0))/(2*(1-t0)) <= 2
    assert 1+t0+2+2*t0+16*t0**4 <= 4
    assert 1+2+2+16*t0**2 <= 8
    assert 1+2*t0+2+16*t0 <= 4 and 2+16 == 18
    assert 32-8-16 > 0 and 16**2*t0 <= F(1,4)
    assert 56*t0+6 < 8 and 2**2*8 <= 6**2
    assert 56*12*F(1,32) + 2*64+16 <= 200 and 128 < 12**2
    assert 2*200**2 == 80000
    # A signed interpolation pair at a range of rational scales.
    count = 0
    for t in (t0, F(1,2048)**3, F(1,10240)**3, F(1,2**120)):
        for k in (1,3,7,12,20):
            nodes = [F(-1),F(0),t,F(1)] + [F(i*i)/t for i in range(1,k+1)]
            dp = {x:prod(x-u for u in nodes if u != x) for x in nodes}
            w = {x:dp[0]/dp[x] for x in nodes}
            S = sum(y for y in w.values() if y > 0)
            assert 1 <= S <= 4 and w[t] < 0 < w[1]
            assert t/8 <= -w[-1] <= t and -w[-1]/S >= t/32
            assert abs(w[t]) <= 2 and w[1] <= 2*t
            assert all(abs(w[x]) <= 8*t/x**3 for x in nodes[4:])
            assert max(nodes) == k**2/t
            for exponent in range(k+3):
                assert sum(y*x**exponent for x,y in w.items()) == 0
            for sign in (-1,1):
                law = {x:abs(y)/S for x,y in w.items() if y*sign > 0}
                assert sum(law.values()) == 1
                assert sum(y*abs(x) for x,y in law.items()) <= 8*t
                assert sum(y*x*x for x,y in law.items()) <= 4*t
                if sign < 0:
                    assert sum(y*x*x for x,y in law.items() if x > 0) <= 18*t*t
            b_over_d = t**6/(64*k**4)
            assert 2*max(nodes)**2/t**4*b_over_d == F(1,32)
            count += 1
    # Initial interval vs terminal interval: nonpositive covariance for
    # arbitrary weights on a finite ordered support (including zeros).
    for weights in product(range(3),repeat=5):
        total = sum(weights)
        for i,j in product(range(6),repeat=2):
            assert total*sum(weights[j:i]) <= sum(weights[:i])*sum(weights[j:])
    # Projection-centered comparison and moment computation on a rational example.
    P = ((F(9,25),F(12,25)),(F(12,25),F(16,25)))
    B = ((F(1,9),F(-1,3)),(F(-1,3),F(2,7)))
    R = tuple(tuple(a+b for a,b in zip(u,v)) for u,v in zip(B,P))
    assert tr(P) == fro(P,P) == 1
    second = F(0)
    for x,prob in gaussian_fourth_rule(2):
        px = mv(P,x)
        assert mv(P,px) == px
        h = quad(R,x)-tr(R)
        assert h-(dot(px,px)-1) == quad(B,x)-tr(B)
        second += prob*h*h
    assert second == 2*fro(R,R)
    print("PASS  %d scaled interpolation pairs, all-distance constants and cylinder checks" % count)


def quadratic_tests():
    constants()
    moments()
    gaussian_identities()
    paths_and_hulls()
    grid_and_steps()
    budgets()
    cap_check()
    all_distances()


def main():
    general_tests()
    extended_hull_check()
    truncated_normal_check()
    quadratic_tests()
    test_anchor_dilation_shift_sign()
    print("PASS (finite exact checks only)")


def test_anchor_dilation_shift_sign():
    from fractions import Fraction
    passed = 0
    wrong_sign_failures = 0
    for p in (Fraction(1), Fraction(3)):
        for q in (Fraction(1), Fraction(2)):
            for c in (Fraction(-3, 2), Fraction(-1), Fraction(0), Fraction(1), Fraction(4, 3)):
                for sig in (Fraction(5, 4), Fraction(13, 12), Fraction(101, 100)):
                    b_good = (Fraction(1) - Fraction(1) / sig) * c
                    b_bad = (Fraction(1) / sig - Fraction(1)) * c
                    for j in range(-12, 13):
                        x = Fraction(j, 6)
                        assert c + sig * (x + b_good - c) == sig * x
                        g = lambda z: max(p * (z - c), q * (c - z))
                        assert g(sig * x) == sig * g(x + b_good)
                        passed += 1
                        if g(sig * x) != sig * g(x + b_bad):
                            wrong_sign_failures += 1
    assert passed == 1500 and wrong_sign_failures > 0, (passed, wrong_sign_failures)
    print(f"PASS  anchor-dilation shift regression ({passed}/1500 exact rational cases; reversed sign fails {wrong_sign_failures})")

if __name__ == "__main__":
    main()

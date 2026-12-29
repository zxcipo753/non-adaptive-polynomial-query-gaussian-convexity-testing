#!/usr/bin/env python3
"""Deterministic exact checks for the Gaussian convexity manuscripts.

Uses no files or third-party packages.  A finite replay does not prove the
transport theorem, the concentration inequalities, or correctness on all sets.
"""
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, isqrt, prod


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


def normal(k):
    if k < 0 or k % 2:
        return 0
    return prod(range(1, k, 2))


def transport_check():
    # Full Gaussian dilation control for (11)-(14), as in the audited verifier.
    # Source = N(0,r^2), X=p/r, Y=(1+t*h)X.
    count = 0
    for r, delta, t in product((F(1, 3), F(3, 8), F(9, 10)),
                               (F(1, 4), F(2, 3)), (F(1, 13), F(1, 3))):
        h = delta*(1/r-r)
        check(h > 0 and -h/(r*delta)-1 == -1/r**2, "score in (12)")
        for i in range(2, 25, 2):
            first_order = h*i*normal(i)
            field = (delta/r)*i*(i-1)*normal(i-2)
            moment_term = -delta*r*i*normal(i)
            difference = ((1+t*h)**i-1)*normal(i)/t
            check(first_order == field+moment_term <= difference, "score correction")
            count += 1
    print("Transport sign controls:", count)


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
        root_n, root_L, p = 2**16, 7, 2**17
        check(p*root_n**2 == 2**(root_L**2), "ambient dimension")
        c = (F(sign1*3*root_L), F(0))
        z = (c[0], F(root_n, 2))
        m, rho = p**2*root_L**2, F(1, p*root_L)
        w = (c[0], F(root_n, m))
        a = (rho*z[0]/lam, rho*z[1]/lam + sign2*2*root_L)
        alpha = 2*lam/(m*rho)
        y = tuple((w[i]-alpha*a[i])/(1-alpha) for i in range(2))
        check(0 < alpha < F(1, 2), "mixture coefficient")
        check(sum((u-v)**2 for u, v in zip(y, c)) <= F(128, p)**2,
              "correction point is in anchor ball")
        check(tuple((1-alpha)*y[i]+alpha*a[i] for i in range(2)) == w, "endpoint hull")
    check(2**16//8 > 1001 and 2**32//128 > 1001, "exceptional endpoint exponents")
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
    check(F(25*3, 512) < F(1, 4) and 25*F(4, 512)**2 < F(1, 4),
          "good-anchor variance constants")
    # Primitive increments for equally spaced Gaussian probability strips.
    for k in range(1, 41):
        primitive = [F(j % 2, 2*k) for j in range(2*k+1)]
        check(max(primitive[j]-primitive[i] for j in range(2*k+1)
                  for i in range(j+1)) == F(1, 2*k), "strip discrepancy")
    print("Shared-scale cancellation, variance and finite-point obstruction passed")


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
    check(2*17**2+256 <= 32**2 and normal(16) < 7**8, "paired tail bound")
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
    radius2 = 16*n*log
    m2 = 1/(p*p*n*log)
    w2 = m2/(p*p)
    check(w2 >= t**-6 and 64*m2 < 1, "margin")
    check(1/t**3+e/4+1/p < e, "distance implication")
    check(98/p < e/32 and e/4-96/p > e/8 and e*p/16 == 4096, "loss margins")
    check((e/4)**4/4 >= 1/p**4, "anchor measure")
    check((t**2-1)**2 >= 64*radius2*(p/128)**2, "net cardinality base")
    check(2**16*log/(p**2*log)**2 <= (128/p)**2, "small ambient radius")

    def search(ratio2):
        k = ceil_log2_sqrt(4*ratio2)
        centers, cost = 0, 0
        for j in range(k+1):
            a = F(4**j, 4)
            num = ceil(512*log*a)
            blocks = ceil(2**14*ratio2/a)
            centers += num
            cost += (256*log+1)*num*blocks
        check(centers <= 3000*log*ratio2, "center total")
        check(cost <= 2**32*log**2*(k+1)*ratio2, "probe total")
        return k, centers, cost

    def routine(b2, d2):
        return (256*log+1)*ceil(256*b2/d2)

    # Case I
    cap2 = p**2*log
    inv_s4 = cap2/w2
    ratio2 = 16*n**2*cap2*inv_s4/w2
    check(ratio2 == 16*n**4*p**12*log**4 <= t**20, "case I squared ratio")
    check((n*n+n)*inv_s4 <= t**26, "tail amplification")
    k, count, cost = search(ratio2)
    check(k+1 <= 12*log and count <= t**23 and cost <= t**27, "case I crude caps")
    anchors = ceil(10*p**4)
    loss = routine(1, (e/32)**2)*(1+routine(cap2, m2*(e/64)**2))
    calls1 = routine(1, (e/8)**2)+anchors*(cost+loss)
    check(anchors <= t**5 and calls1 < t**40, "case I calls")

    # Exact two-ray counts (46).  With beta=n^(-1/q), all relevant
    # ceilings here reduce to degree-q integer root comparisons.
    paired_counts = []
    ratio0 = 4*cap2*inv_s4/w2
    k0, count0, _ = search(ratio0)
    check(ratio0 == 4*n**2*p**12*log**4 and count0 <= count, "mean envelope")
    for q in (4, 2):
        depth = 1 if q == 4 else ceil_log2_sqrt(cap2*t**500)
        check(depth <= 254*log, "pair bisection length")
        block = 256*log+1
        pilot = block*ceil_root((256*25**2*16)**q*n**2, q)
        paired_search = 0
        for j in range(k0+1):
            norm2 = F(4**j, 4)
            batch = ceil_root((2**14*ratio2/norm2)**q/n, q)
            paired_search += block*ceil(512*log*norm2)*batch
        check(paired_search**q*n <= (2**32*log**2*(k0+1)*ratio2)**q, "pair sum")
        total = depth*(routine(1, (e/8)**2)+anchors*(loss+2*(paired_search+count0*pilot)))
        check(total < t**45, "complete paired count")
        paired_counts.append(total)

    # Case II
    cap = p**2*log
    v2 = 256*cap**2*log
    inv_s4 = 1024*log*v2/w2
    d2 = w2/(256*n*inv_s4)
    ratio2 = 16*n**2*v2*inv_s4/w2
    check(ratio2 == 2**30*n**4*p**16*log**9 <= t**30, "case II squared ratio")
    check(0 < d2/v2 <= e/16 and d2 <= w2, "detection probability")
    depth = ceil_log2_sqrt(4096*cap**2*log/d2)
    check(depth <= 20*log and cap**2/4**depth <= d2/(4096*log), "bisection")
    trials = ceil(16*v2/d2)
    check(trials == ceil(256*ratio2/n) <= t**32, "directional trials")
    k, count, cost = search(ratio2)
    check(k+1 <= 17*log and count <= t**33 and cost <= t**37, "case II crude caps")
    sample0 = ceil(512*radius2*(p/128)**2*n*log)
    sample1 = ceil(2**14*n/e)
    check(sample0 >= 16 and sample1 >= 16, "positive count tails")
    check(F(2*n, sample1)/e <= F(1, 8192), "new mean")
    calls2 = (ceil(8*sample0/e)+1+ceil(8*sample1/e)+trials
              +(depth+1)*(cost+(4+3*n)*trials))
    check(calls2 <= t**50, "case II calls")
    # Improved one-sided test (53).  beta=n^(-1/2), a^2/V^2=beta/(256*L).
    k0 = ceil_log2_sqrt(ratio2/n**2)
    qp = 0
    for j in range(k0+1):
        norm2 = F(4**j, 4)
        mb = ceil_root((2**14*64*ratio2/norm2)**2/n, 2)
        qp += 2*ceil(512*log*norm2)*(routine(16, F(1, 16*n))+(256*log+1)*mb)
    jr = 2**16*n
    jg = ceil_root((16*256*log)**2*n, 2)
    jd = ceil_root((64*256*log)**2*n, 2)
    gc = (256*log+1)*ceil_root((2**24*log*n)**2*n, 2)
    dg = 2*jr+jg*gc+2*jd
    check(qp <= t**40 and dg <= t**10 and jg*jd <= t**20, "adaptive list caps")
    # Square twice to compare a^2/16 against two squared terms with beta.
    # It is sufficient for each of the two terms in (48) to be <= a/8.
    # s^4=1/inv_s4, delta^2<=d^2/(4096*L).
    a4 = v2**2/(256**2*log**2*n)
    check(4**4/(inv_s4*(128/p)**4) <= a4/8**4 and
          (400*d2/4096)**2 <= a4/8**4, "scale comparison (48)")
    improved = (ceil(8*sample0/e)+1+ceil(8*sample1/e)+trials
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
    check(F(24, 128) <= F(1, 2), "anchor ball pays for correction")
    check(F(4, 2**17) < F(1, 2), "alpha")
    check(2**16//(4*16) == 1024 and 2**16//(2*16) == 16*128, "supports")
    check(4*F(3, 4)**2/2 >= 1, "positive count Chernoff")
    check(64-2-2 >= 40, "net union")
    check(37+3-1000 < -401 and 33+1+32+5-500 < -401, "adaptive union")
    # Use euler's number >2 and T>=2^17.
    t = F(2**17)
    estimation = 2*t**-216
    convex_error = estimation+F(1, 2**10)+64*t**(23-470+6)
    far_error = estimation+t**(5-96)
    one_error = (F(3, 2**16)+t**-40+t**-96+t**(33-256)
                 +t**-400+F(1, 8192))
    improved_error = one_error+F(2, 2**16)+F(9, 16)**32+t**-223+t**-246
    check(max(convex_error, far_error, one_error, improved_error) < F(1, 100), "error union")
    print("Margin, drift, net, conditional estimates and error unions passed")


def exponent_check():
    # Entries are powers of n, 1/e and L.  Use rational exponents so the
    # square roots in the parameters are kept until after multiplication.
    def mul(*terms):
        return tuple(sum(column) for column in zip(*terms))

    def power(x, k):
        return tuple(v*k for v in x)

    def plus(*terms):
        return tuple(max(column) for column in zip(*terms))

    def mean(ratio):
        return mul(power(ratio, 2), log)

    n, p, log = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    root_l = power(log, F(1, 2))
    root_n = power(n, F(1, 2))
    inv_m = mul(p, root_n, root_l)
    inv_w = mul(inv_m, p)

    def matrix_counts(v, inv_s2):
        ratio = mul(n, v, inv_s2, inv_w)
        return mul(power(ratio, 2), power(log, 3))

    cap = mul(p, root_l)
    search1 = matrix_counts(cap, mul(cap, inv_w))
    loss = mul(mean(p), mean(mul(cap, inv_m, p)))
    calls1 = plus(mean(p), mul(power(p, 4), plus(search1, loss)))
    check(search1 == (4, 12, 7) and loss == (1, 8, 4), "case I components")
    check(calls1 == (4, 16, 7), "case I total")

    v = mul(p, p, log, root_l)
    inv_s2 = mul(v, root_l, inv_w)
    inv_d = mul(inv_s2, inv_w, root_n)
    trials = power(mul(v, inv_d), 2)
    search2 = matrix_counts(v, inv_s2)
    h0 = mul(n, n, power(p, 3), log, log)
    h1 = mul(n, p, p)
    calls2 = plus(h0, h1, trials, mul(log, plus(search2, mul(n, trials))))
    check(search2 == (4, 16, 12) and trials == (3, 16, 9), "case II components")
    check(calls2 == (4, 16, 13), "case II total")
    paired = []
    for q in (4, 2):
        beta = power(n, -F(1, q))
        tree_cost = (0, 0, 0) if q == 4 else log
        center_ratio = mul(cap, cap, inv_w, inv_w)
        pilot = mul(power(center_ratio, 2), log, log, power(beta, -2))
        matrices = mul(search1, beta)
        paired.append(mul(tree_cost, power(p, 4), plus(loss, pilot, matrices)))
    check(paired == [(F(15, 4), 16, 7), (F(7, 2), 16, 8)], "paired exponents")
    beta = power(n, -F(1, 2))
    pilot = mul(power(mul(v, inv_s2, inv_w), 2), log, log, power(beta, -2))
    high_var = mul(log, power(beta, -1))
    gradient = mul(high_var, mean(mul(root_n, power(high_var, F(1, 2)))))
    improved = plus(h0, h1, mul(log, plus(mul(search2, beta), trials, gradient, pilot)))
    check(pilot == (3, 16, 11) and gradient == (2, 0, 3), "variance search powers")
    check(improved == (F(7, 2), 16, 13), "improved one-sided total")
    print("Exponents (n, 1/epsilon, log) for (28), (42), both versions of (46), (53):")
    for triple in (calls1, calls2, *paired, improved):
        print("  ", ", ".join(map(str, triple)))


def main():
    transport_check()
    score_check()
    segment_check()
    brackets_check()
    search_check()
    endpoint_check()
    pairing_check()
    heat_check()
    constants_check()
    dimensions = (1, 2, 3, 13, 1024, 2**19, 2**22, 10**8)
    epsilons = (F(1), F(1, 2), F(2, 5), F(1, 100), F(13, 10007), F(1, 10**8))
    counts = [query_counts(n, e) for n, e in product(dimensions, epsilons)]
    print("Exact ceiling budgets passed on", len(counts), "parameter pairs")
    print("At n=1 and epsilon=1/2, budget digit counts:", *(len(str(a)) for a in counts[1]))
    exponent_check()
    print("PASS (finite exact checks only)")


if __name__ == "__main__":
    main()

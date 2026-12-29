#!/usr/bin/env python3
"""Exact finite checks for Gaussian convexity testing. Standard library only.

The manuscript proves the transport, approximation, and testing theorems.
This script checks identities, signs, and quantitative budgets only.
"""
from fractions import Fraction as F
from itertools import product
from math import ceil, factorial


def check(ok, info):
    if not ok:
        raise ArithmeticError(info)


def coeff_deriv(p):
    return [i * c for i, c in enumerate(p)][1:]


def moment(p, d):
    """Lebesgue integral of u^d p(u) from -1 to 1."""
    return sum((c * F(2, k + d + 1) for k, c in enumerate(p)
                if (k + d) % 2 == 0), F(0))


def kernel_checks():
    k = [F(35, 32) * a for a in [1, 0, -3, 0, 3, 0, -1]]
    kp = coeff_deriv(k)
    kpp = coeff_deriv(kp)
    check(moment(k, 0) == 1, "mass")
    check(F(factorial(7), factorial(3)**2 * 2**7) == k[0], "fourth of seven")
    for p in (k, kp, kpp):
        for x in (-1, 1):
            check(sum(c*x**i for i, c in enumerate(p)) == 0, "endpoint")
    check(6*k[0] <= 7 and 30*k[0] <= 33, "kernel derivative bounds")
    check(max(2*33, 4*7**2) <= 256, "one draw envelope")
    for a in range(17):
        expected = a*(a-1)*moment(k, a-2) if a >= 2 else 0
        check(F(2, 2)*moment(kpp, a) == expected, ("diagonal", a))
        for b in range(17):
            expected = a*b*moment(k, a-1)*moment(k, b-1) if a*b else 0
            actual = F(4, 2**2)*moment(kp, a)*moment(kp, b)
            check(actual == expected, ("off diagonal", a, b))
    print("Kernel normalization, endpoints, envelopes and 306 Hessian moments passed")


def transport_checks():
    # Exact unbounded Gaussian model for the sign of (11)-(14).
    # p has law N(0,sigma^2), X=p/sigma, Y=(1+t*d)*X.
    # d = delta*(1/sigma - sigma) enforces stationarity.
    total = 0
    for sigma, t, delta in product([F(1, 2), F(3, 4), F(2, 7)],
                                   [F(1, 3), F(1, 7)], [F(1, 4), F(5, 6)]):
        d = delta*(1/sigma - sigma)
        check(d > 0 and -d/(sigma*delta)-1 == -1/sigma**2, "score sign")
        for j in range(1, 9):
            # F(x)=x^(2j), divide expectations by E[X^(2j-2)].
            true = ((1+t*d)**(2*j)-1)*(2*j-1)/t
            matrix = delta*(2*j)*(2*j-1)/sigma
            correction = -delta*sigma*2*j*(2*j-1)
            check(matrix+correction == d*2*j*(2*j-1) <= true, "Taylor sign")
            total += 1
    print("Gaussian scaling and score orientation passed on", total, "cases")


def compact_matrix_checks():
    # On D=[-1,1]^2 use B=v v^T b(x)b(y), b=(1-x^2)^2, v=(1,-2).
    # B and its first derivatives vanish on the boundary. Work before
    # conditioning. Every one-dimensional integral is a pair giving its
    # coefficients of integral(phi) and phi(1) exactly, not rounded normals.
    b = [1, 0, -2, 0, 1]

    def adj(p):
        q = [0] + p
        for j, c in enumerate(coeff_deriv(p)):
            q[j] -= c
        return q

    def integrate(p, degree):
        a, c = 0, 0
        for j, w in enumerate(p):
            k = j + degree
            if k % 2 == 1:
                continue
            u, v = 1, 0
            for i in range(2, k+1, 2):
                u, v = (i-1)*u, (i-1)*v - 2
            a, c = a+w*u, c+w*v
        return a, c

    def tensor(x, y):
        return x[0]*y[0], x[0]*y[1]+x[1]*y[0], x[1]*y[1]

    def combine(terms):
        return tuple(sum(weight*tup[i] for weight, tup in terms) for i in range(3))

    zero = (0, 0, 0)
    r = [b, adj(b), adj(adj(b))]
    # h = sum of Gaussian double adjoints applied to B_ij.
    # A common positive scaling can make |h| <= 1 on the square.
    def lhs(i, j):
        return combine([(c, tensor(integrate(r[a], i), integrate(r[2-a], j)))
                        for a, c in enumerate([4, -4, 1])])

    def base(i, j):
        if min(i, j) < 0:
            return zero
        return tensor(integrate(b, i), integrate(b, j))

    for i, j in product(range(13), repeat=2):
        rhs = combine([(i*(i-1), base(i-2, j)), (-4*i*j, base(i-1, j-1)),
                       (4*j*(j-1), base(i, j-2))])
        check(lhs(i, j) == rhs, ("matrix pairing", i, j))
    check(lhs(0, 0) == lhs(0, 1) == lhs(1, 0) == zero, "affine")
    check(lhs(1, 1) != zero, "mixed sign must be detected")
    print("Conditioned Gaussian matrix pairing passed on 169 monomials")


def loss_checks():
    def clip(q):
        return min(1, max(0, q))
    # Normalize (F-1) and (G-1) in units of m. Include both sides of every tie.
    n = 0
    for y, u, v in product((0, 1), [F(i, 8) for i in range(-24, 25)],
                            [F(i, 8) for i in range(-24, 25)]):
        loss = clip(1+(2*y-1)*u)
        check(int(y != int(v <= 0)) <= loss + abs(v-u), ("threshold", y, u, v))
        n += 1
    print("Label loss and threshold ties passed on", n, "cases")


def bits(k):
    return (200*k).bit_length()


def reps(B, d, k):
    count = ceil(2*(F(B)/d)**2*bits(k))
    check(count*d*d >= 2*B*B*bits(k) and 2**bits(k) >= 200*k, "Hoeffding")
    return count


def check_counts(n, e):
    b0 = 100*n/e
    R = n*b0
    r = e/(100*n*n)
    m = e/(2048*n*(2+R))
    s = m*r/(2*n)
    M = 4*(R+1)/r
    W = m*e/4
    A = 256*M/s**2
    C = n*A
    check(n/b0**2 <= e/100, "box")
    check(e/4-e/100-2*n*n*r >= e/5, "anchor")
    check((2*R+n*s)/r < M and n*s/r == m/2, "gauge smoothing")
    check(4*m < F(1, 2) and 16*n*(2+R)*m == e/128, "shell")
    check(e/100 + e/4 + W/m < e, "distance")
    d0, d2 = m*e/32, W/(8*n*n)
    check(e/32+d0/m == e/16 and e/128+e/16 < e/8 < e/4-e/16, "loss budget")
    check(n*d2 < W/(4*n) and -W/(2*n)+n*d2+W/(4*n) < 0, "matrix budget")
    prob = W**2/(2*C**2)
    check(0 < prob < 1 and W**2/4+C**2*prob < W**2, "detection")
    N0 = reps(1, e/8, 1)
    J = ceil(50/e)
    N = reps(1, e/32, J) + ceil(2*(C/W)**2*bits(J))
    Q = J*N*(1+n*n)
    N1, N2 = reps(M, d0, Q), reps(A, d2, Q)
    check(J*e/5 >= 10 and 2**10 > 100, "miss good anchor")
    check(N*prob >= bits(J) and 2**bits(J) >= 200*J, "miss curvature")
    check(J*N*(1+n*(n+1)//2) <= Q, "number of scalar estimates")
    return N0 + J*N*(1+N1+n*(n+1)//2*N2)


def all_parameter_checks():
    # Clear denominators and work in Z[x,y], x=n-1 and y=1/e-2.
    # A positive constant and nonnegative coefficients suffice on this quadrant.
    class Poly(dict):
        def __add__(self, other):
            out = Poly(self)
            for key, c in poly(other).items():
                out[key] = out.get(key, 0) + c
            return out

        __radd__ = __add__

        def __mul__(self, other):
            out = Poly()
            for (i, j), c in self.items():
                for (r, s), d in poly(other).items():
                    key = (i+r, j+s)
                    out[key] = out.get(key, 0) + c*d
            return out

        __rmul__ = __mul__

        def __sub__(self, other):
            return self + (-1)*other

    def poly(v):
        return v if isinstance(v, Poly) else Poly({(0, 0): v})

    def pos(p, label):
        check(p.get((0, 0), 0) > 0 and min(p.values()) >= 0, label)

    n, q = 1 + Poly({(1, 0): 1}), 2 + Poly({(0, 1): 1})
    b0 = 100*n*q
    R, ir = n*b0, 100*n*n*q
    im = 2048*n*(2+R)*q
    inv_s, M, iw = 2*n*im*ir, 4*(R+1)*ir, 4*im*q
    C = 256*n*M*inv_s*inv_s
    pos(b0*b0-100*n*q, "Gaussian tail")
    pos(ir-50*n*n*q, "anchor after tail charge")
    pos(im-8, "dilation range")
    pos((M-2*R*ir)*inv_s-n*ir, "excluded scales untruncated")
    check(not any((im-128*16*n*(2+R)*q).values()), "shell identity")
    pos(C*iw-1, "C exceeds W")
    # Residuals after canceling e, W/n or W^2 as appropriate.
    check(F(1, 4)+F(1, 8) < F(1, 2) < 1-F(1, 8), "mass cutoff")
    check(F(1, 128)+F(1, 16) < F(1, 8) < F(1, 4)-F(1, 16), "loss cutoff")
    check(F(1, 100)+F(1, 4)+F(1, 4) < 1, "soundness")
    check(F(1, 4)+F(1, 2) < 1, "curvature hit")
    check(F(1, 8) < F(1, 4) < F(1, 2)-F(1, 8), "spectral shift")
    print("Polynomial and rational budget checks passed for n >= 1, 0 < e <= 1/2")


def growth():
    # Componentwise upper exponents of (n,1/e,log(2n/e)).
    # All arguments of bit_length grow at most polynomially in n/e.
    def mul(*terms):
        return tuple(sum(t[i] for t in terms) for i in range(3))

    def add(*terms):
        return tuple(max(t[i] for t in terms) for i in range(3))

    def mean_count(ratio):
        return mul(ratio, ratio, log)

    n, inv_e, log = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    R = inv_r = mul(n, n, inv_e)
    inv_m = mul(n, R, inv_e)
    inv_s = mul(inv_m, inv_r, n)
    M = mul(R, inv_r)
    inv_W = mul(inv_m, inv_e)
    A = mul(M, inv_s, inv_s)
    C = mul(n, A)
    N = add(mean_count(inv_e), mean_count(mul(C, inv_W)))
    N1 = mean_count(mul(M, inv_W))
    N2 = mean_count(mul(A, n, n, inv_W))
    total = add(mul(inv_e, inv_e), mul(inv_e, N, add(N1, mul(n, n, N2))))
    check(total == (84, 45, 2), "growth")
    print("Query exponents for n, inverse proximity and logarithm =", total)


def main():
    kernel_checks()
    transport_checks()
    compact_matrix_checks()
    loss_checks()
    all_parameter_checks()
    dim = [1, 2, 3, 7, 16, 37, 101, 1024, 10**6]
    eps = [F(1, 2), F(2, 5), F(1, 10), F(13, 1001), F(1, 1000), F(1, 10**9)]
    counts = [check_counts(n, e) for n, e in product(dim, eps)]
    check(min(counts) > 0, "positive counts")
    check(7*10**133 < counts[0] < 8*10**133, "budget for n=1 and epsilon=1/2")
    check(max(F(4, 100), F(3, 100)+F(1, 200)) < F(1, 3), "union bound")
    check(2*6*(F(1, 2)-F(4, 100))**2 >= 1, "majority")
    print("Sample counts and budgets passed on", len(counts), "parameter pairs")
    growth()
    print("PASS (exact finite checks only)")


if __name__ == "__main__":
    main()

"""Finite exact checks of the signing and convex combination arguments.

These are local tests, not implementations of the full asymptotic algorithms.
No numerical exponential, logarithm or square-root approximation is used.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, floor, isqrt, prod


def require(test):
    if not test:
        raise AssertionError("identity or inequality failed")


def dot(a, b):
    return sum((x*y for x, y in zip(a, b, strict=True)), Q(0))


def rational_tilt(m, k, D):
    if not (m >= 1 and 0 <= D < k):
        raise ValueError("require m >= 1 and 0 <= D < k")
    scale = m**4
    return Q(isqrt(scale**2 * (k+D) // (k-D)), scale)


def sign_factor(row, xi, k, D, w, direction):
    lam = (w*w-1)/(w*w+1)
    C = (w+1/w)/2
    return (w**(-D) * C**k *
            prod(1+direction*lam*a*s for a, s in zip(row, xi, strict=True)))


def tilts():
    count = 0
    for m in range(2, 13):
        for k in range(1, m+1):
            for D in range(k):
                w = rational_tilt(m, k, D)
                opt2 = Q(k+D, k-D)
                require(1 <= w*w <= opt2 < (w+Q(1, m**4))**2)
                lam = (w*w-1)/(w*w+1)
                C = (w+1/w)/2
                require(C*(1+lam) == w and C*(1-lam) == 1/w)
                require(0 <= lam <= Q(D, k))
                # Squaring the expression eliminates the optimal radical.
                ratio2 = (C**(2*k) * w**(-2*D) * opt2**D
                          / Q(k*k, k*k-D*D)**k)
                require(1 <= ratio2 <= 1/(1-Q(k, m**8)))
                count += 1
    print("Exact grid tilts and squared comparison with optimum", count)


def sign_chords():
    k, D = 2, 1
    w = rational_tilt(3, k, D)
    grid = [Q(i, 2) for i in range(-2, 3)]
    vectors = list(product(grid, repeat=3))
    checked = boundary = 0
    for row in vectors:
        if sum(map(abs, row)) > k:
            continue
        for xi in vectors:
            raw = dot(row, xi)
            for sign in (-1, 1):
                F = sign_factor(row, xi, k, D, w, sign)
                delta = sign*raw-D
                # Clear quarter units in the stronger pointwise chord.
                require(F**4 >= w**int(4*delta))
                checked += 1
                if delta >= 0:
                    require(F >= 1)
                    boundary += 1
    print("Signed row chord tests", checked, "at or beyond a face", boundary)


def sign_steps():
    # Deterministic signed and half-integral rows, one row of exact mass k.
    m, k, D = 11, 20, 14
    A = [[Q(1)]*k]
    A += [[Q(((13*i + j*j + i*j) % 5)-2, 2) for j in range(k)]
          for i in range(1, m)]
    require(all(sum(map(abs, row)) <= k for row in A))
    w = rational_tilt(m, k, D)

    def potential(xi):
        return sum(sign_factor(row, xi, k, D, w, s)
                   for row in A for s in (-1, 1))

    xi = [0]*k  # y = 1/2
    F = potential(xi)
    require(F == 2*m*((w+1/w)/2)**k / w**D and F < 1)
    for j in range(k):
        xi[j] = -1
        lo = potential(xi)
        xi[j] = 1
        hi = potential(xi)
        require(lo+hi == 2*F)
        xi[j] = -1 if lo <= hi else 1
        F = min(lo, hi)
        require(F == potential(xi) and F < 1)
        require(max(abs(dot(row, xi)) for row in A) < D)
    print("Signed conditional endpoints", k, "rows", m, "threshold", D,
          "max error", max(abs(dot(row, xi)) for row in A))


def convex_chords():
    # Sample size 3, starting probabilities (5,3,2,2)/12. Split the
    # first column, whose expected count is 5/4, into two equal types.
    k = 3
    y0 = (Q(1), Q(1, 4), Q(3, 4), Q(1, 2), Q(1, 2))
    v0 = (Q(1), Q(1), Q(0), Q(1, 4), Q(3, 4))
    require(sum(y0) == k)
    require(dot(y0, v0) == k*dot([Q(i, 12) for i in (5, 3, 2, 2)], v0[1:]))
    grid = [tuple(Q(a, 4) for a in t)
            for t in product(range(5), repeat=5) if sum(t) == 4*k]
    checked = boundary = vertices = 0
    for v in (v0, tuple(1-a for a in v0)):
        b = dot(y0, v)
        mu = b/k
        for w in (Q(3, 2), Q(2), Q(5, 2)):
            M = 1+mu*(w-1)
            r = [(1+a*(w-1))/M for a in v]
            require(dot(y0, [a-1 for a in r]) == 0)
            for D in (Q(1, 2), Q(3, 4)):
                exponent = floor(b+D)
                prefactor = M**k * w**(-exponent)

                def value(y):
                    return prefactor*prod(1+u*(a-1) for u, a in zip(y, r))

                require(value(y0) <= prefactor)
                for y in grid:
                    F = value(y)
                    hit = dot(v, y)
                    # Clear sixteenth units in the chord inequality.
                    require(F**16 >= w**int(16*(hit-exponent)))
                    checked += 1
                    if hit >= b+D:
                        require(F >= 1)
                        boundary += 1
                    if all(a in (0, 1) for a in y):
                        direct = w**(-exponent)*prod(1+v[j]*(w-1)
                                                     for j in range(len(v)) if y[j])
                        require(F == direct)
                        vertices += 1
    print("Fixed-total convex chords", checked, "at or beyond a face", boundary,
          "integral product identities", vertices)


def subset_moments():
    # Enumerate ordered weights a_i/5 on k places via stars and bars.
    # Integer u_i = 5k(a_i/5-1/k) leaves the moment bounds homogeneous.
    tested = uniform = 0
    for k in range(2, 8):
        subsets = [list(combinations(range(k), s)) for s in range(1, k)]
        for cuts in combinations(range(1, 5+k), k-1):
            ends = (0, *cuts, 5+k)
            u = [k*(b-a-1)-5 for a, b in zip(ends, ends[1:])]
            norm2 = sum(a*a for a in u)
            require(sum(u) == 0)
            for s, blocks in enumerate(subsets, start=1):
                Z = [sum(u[i] for i in J) for J in blocks]
                N = comb(k, s)
                m2, m4 = sum(a*a for a in Z), sum(a**4 for a in Z)
                pos = sum(a >= 0 for a in Z)
                require(len(Z) == N and sum(Z) == 0)
                require(m2*k*(k-1) == N*s*(k-s)*norm2)
                # E(Z-Z')^4 = 2 E Z^4 + 6(E Z^2)^2 for independent copies.
                require(m4*N <= 2*m4*N+6*m2*m2 <= 12*N*N*norm2**2)
                if norm2:
                    require(4*pos*m4 >= m2*m2 and pos > 0)
                else:
                    require(pos == N)
                    uniform += 1
                tested += 1
    print("Weighted subset second and fourth moments and positive mass", tested,
          "uniform cases", uniform)


if __name__ == "__main__":
    tilts()
    sign_chords()
    sign_steps()
    convex_chords()
    subset_moments()
    print("PASS (finite ingredient tests only)")

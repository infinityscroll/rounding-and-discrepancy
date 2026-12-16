"""Exact final rounding from the appendix, for Python 3.10+.

Call round_fractional(M, y, c) with integers or fractions.Fraction values.
For m rows, use 0 <= u <= m columns, |M_ij| <= 1, y in the unit cube
and nonnegative costs c. The result is a tuple of u integer bits. The
empty tuple is allowed for a caller with no remaining fractions.

This implements the discrepancy lemma alone. Run directly for finite
tests, or import alongside directions.py without running any tests.
"""

from fractions import Fraction as Q
from math import isqrt

if __package__:
    from .directions import direction, dot, expand, projection, step
else:
    from directions import direction, dot, expand, projection, step


def _vector(values):
    result = []
    for a in values:
        if not isinstance(a, (int, Q)):
            raise TypeError("expected integers or Fraction values")
        result.append(Q(a))
    return tuple(result)


def _check(ok, message):
    if not ok:
        raise AssertionError(message)


def _freeze(frozen, d, T2):
    # U_i >= 8**p iff d_i**2 >= 7*T2. Store the displacement only
    # to check invariance. Projection always uses the original normal.
    for i, a in enumerate(d):
        if i in frozen:
            _check(frozen[i] == a, "frozen row moved")
        elif a*a >= 7*T2:
            frozen[i] = a


def _derivatives(M, z, d, p, T2):
    # Multiply F by T2**p, a constant that cancels from both log
    # derivatives. For H=T2+d^2, the two derivatives of H**p with
    # respect to d are 2*p*d*H**(p-1) and 2*p*(T2+(2*p-1)*d^2)*H**(p-2).
    n = len(z)
    F = Q(0)
    terms = []
    for row, a in zip(M, d):
        H = T2 + a*a
        w = H**(p-2)
        F += w*H*H
        terms.append((row, 2*p*a*w*H, 2*p*(H + (2*p-2)*a*a)*w))

    def derivatives(v):
        first = second = Q(0)
        for row, b, e in terms:
            r = dot(row, v)
            first += b*r
            second += e*r*r
        f = first/F
        return (f - Q(2*p, n)*dot(z, v),
                second/F - f*f - Q(2*p, n)*dot(v, v))

    return derivatives


def _phase(M, z0, c):
    n, m = len(z0), len(M)
    p = ((8*m - 1)//n).bit_length()  # ceil(log2(8m/n))
    T2 = 256*n*p
    limit = Q(1, n*(1 + isqrt(p - 1)))
    z = z0
    d = [Q(0)]*m
    frozen = {}
    full = clipped = fixed = 0
    previous = None
    while 2*fixed < n:
        # Both sets only grow. Reuse the projection until either changes.
        if previous != (fixed, len(frozen)):
            P = projection(z, [c] + [M[i] for i in sorted(frozen)])
            P = [v for v in P if any(v)]
            previous = fixed, len(frozen)
        v = direction(P, _derivatives(M, z, d, p, T2), Q(p, 4*n))
        t, z = step(z, v, limit)
        reached = sum(a in (0, 1) for a in z)
        if t == limit:
            full += 1
        else:
            _check(reached > fixed, "shortened step missed all endpoints")
            clipped += 1
        _check(full <= 64*p*n**3 and clipped <= n, "step count exceeded")
        fixed = reached
        _check(dot(c, z) == dot(c, z0), "phase cost changed")
        delta = [a-b for a, b in zip(z, z0)]
        d = [dot(row, delta) for row in M]
        _freeze(frozen, d, T2)
        _check(8*len(frozen) <= n, "too many frozen rows")

    _check(all(max(0, abs(a)-1)**2 <= 7*T2 for a in d), "phase error exceeded")
    return z, (n, p, full, clipped, fixed)


def _round(M, y, c):
    M, y, c = tuple(map(_vector, M)), _vector(y), _vector(c)
    m, u = len(M), len(y)
    if not m or u > m or len(c) != u or any(len(row) != u for row in M):
        raise ValueError("expected m >= 1 rows and u <= m columns, costs and entries")
    if any(abs(a) > 1 for row in M for a in row):
        raise ValueError("matrix entries must lie in [-1, 1]")
    if any(not 0 <= a <= 1 for a in y) or any(a < 0 for a in c):
        raise ValueError("expected y in the unit cube and nonnegative costs")

    z = list(y)
    phases = []
    while True:
        live = [j for j, a in enumerate(z) if 0 < a < 1]
        if len(live) < 8:
            break
        rows = [[row[j] for j in live] for row in M]
        values, stats = _phase(rows, [z[j] for j in live], [c[j] for j in live])
        phases.append(stats)
        for j, a in zip(live, values, strict=True):
            z[j] = a

    bits = tuple(int(a) for a in z)  # round the last at most seven down
    _check(dot(c, bits) <= dot(c, y), "cost increased")
    if u:
        # With L = log2(2m/u), the appendix's geometric sum is < 16,
        # giving error < 720 sqrt(u L). Since L < 2*floor(L), this
        # implies the stronger rational check below. It suffices since
        # ln(2m/u) >= (2/3)*floor(L).
        level = (2*m//u).bit_length() - 1
        delta = [a-b for a, b in zip(bits, y)]
        _check(all(3*dot(row, delta)**2 <= 2*2048**2*u*level for row in M),
               "discrepancy certificate failed")
    return bits, phases


def round_fractional(M, y, c):
    """Return integer bits of cost <= c.y and row errors <= 2048 sqrt(u ln(2m/u))."""
    return _round(M, y, c)[0]


def _tests():
    # Compare the derivatives with an independent multiplication of all
    # the unscaled quadratic factors, dropping terms of degree >= 3.
    m = 19
    M = [[Q((3*i+5*j+i*j) % 11 - 5, 5) for j in range(m)] for i in range(m)]
    y = [0] + [Q(1+(5*j) % 7, 9) for j in range(17)] + [1]
    c = [1] + [Q((3*j+1) % 5, 3) for j in range(17)] + [2]
    d = [dot(row, y) - sum(row)/2 for row in M]
    p, T2 = 3, 256*m*3
    derivatives = _derivatives(M, y, d, p, T2)
    for v in M:
        factors = [(1+a*a/T2, 2*a*r/T2, r*r/T2)
                   for a, r in zip(d, (dot(row, v) for row in M))]
        F, df, ddf = map(sum, zip(*(expand([f]*p) for f in factors)))
        _check(derivatives(v) == (df/F - Q(2*p, m)*dot(y, v),
                                  ddf/F - (df/F)**2 - Q(2*p, m)*dot(v, v)),
               "directional derivatives differ from polynomial expansion")
    print("Exact derivative comparisons against polynomial expansion", m)

    bits, phases = _round(M, y, c)
    _check([(n, p, fixed) for n, p, _, _, fixed in phases] == [(17, 4, 9), (8, 5, 4)],
           "expected two phases")
    for n, p, full, clipped, fixed in phases:
        _check(full and clipped, "expected both kinds of step")
        print(f"n={n} p={p} full={full} clipped={clipped} fixed={fixed}")
    error = max(abs(dot(row, bits) - dot(row, y)) for row in M)
    _check(bits[0] == 0 and bits[-1] == 1 and all(type(a) is int and a in (0, 1)
                                                 for a in bits), "invalid bits")
    _check(dot(c, bits) == 7 < dot(c, y) == Q(68, 9) and error == Q(23, 15),
           "unexpected cost or discrepancy")
    print("Signed matrix cost", dot(c, y), "to", dot(c, bits), "max row error", error)

    A = [[int(i == j) for j in range(8)] for i in range(8)]
    half = [Q(1, 2)]*8
    eps = Q(1, 2**521-1)
    _check(round_fractional([[]], [], []) == (), "empty support")
    _check(round_fractional(A, [1] + half[1:], [1]*8) == (1,) + (0,)*7,
           "rounding fewer than eight fractions")
    _check(round_fractional(A, [1-eps] + half[1:], [0]*8) == (1,)*4 + (0,)*4,
           "zero costs or tiny clipping step")
    _check(round_fractional(A, half, [1]*8) == (1,)*4 + (0,)*4,
           "simultaneous endpoints")
    _check(round_fractional(A, half, [1] + [0]*7) == (0,) + (1,)*4 + (0,)*3,
           "first coordinate constrained by cost")
    print("Empty support, seven and eight fractions, zero costs, 521-bit denominator, ties")

    # A full phase on a small matrix cannot reach the freeze threshold.
    # Exercise it separately at sqrt(7*T2) = 5376, with n=5376 and p=3.
    T2, frozen = 256*5376*3, {}
    _freeze(frozen, [5376-eps, -5376, 5376+eps], T2)
    _check(frozen == {1: -5376, 2: 5376+eps}, "incorrect freeze threshold")
    _freeze(frozen, [5376, -5376, 5376+eps], T2)
    _check(len(frozen) == 3, "missing new frozen row")
    # A local move with those three frozen rows, including dependent
    # normals. Check each row again after a projected step.
    rows = [M[0], M[1], M[0]] + M[3:]
    P = projection(y, [c] + [rows[i] for i in sorted(frozen)])
    d = [frozen.get(i, Q(0)) for i in range(m)]
    v = direction(P, _derivatives(rows, y, d, p, T2), Q(p, 4*m))
    t, _ = step(y, v, Q(1, 2*m))
    _freeze(frozen, [a+t*dot(row, v) for a, row in zip(d, rows)], T2)
    _check(len(frozen) == 3, "unexpected frozen row")
    print("Synthetic freeze threshold and projected move with dependent rows")

    invalid = [
        (ValueError, [], [], []),
        (ValueError, [[0, 1]], [1, 0], [0, 1]),
        (ValueError, [[1], []], [0], [1]),
        (ValueError, [[1]], [0], []),
        (ValueError, [[-1-eps]], [0], [0]),
        (ValueError, [[0]], [1+eps], [1]),
        (ValueError, [[0]], [0], [-eps]),
        (TypeError, [[0.0]], [0], [0]),
        (TypeError, [[0]], [0.5], [0]),
        (TypeError, [[0]], [1], [0.0]),
    ]
    for exception, matrix, point, cost in invalid:
        try:
            round_fractional(matrix, point, cost)
        except exception:
            continue
        raise AssertionError("accepted invalid input")
    print("Rejected invalid inputs", len(invalid))
    print("PASS")


if __name__ == "__main__":
    _tests()

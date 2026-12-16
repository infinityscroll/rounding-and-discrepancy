"""Deterministic rounding of an explicitly supplied sparse fractional cover.

Python 3.10+, standard library only. Example from the directory above checks:

    from fractions import Fraction
    from checks.cover import cover
    A = [[int(i != j) for j in range(12)] for i in range(12)]
    z = cover(A, [1]*12, [1]*12, [Fraction(1, 11)]*12, 1, search_to=8)
    print(sum(z))  # 6

The caller supplies x. No LP is solved and optimality is not tested.
The cost guarantees are relative to x. Full asymptotic instances are far
beyond the sizes of the finite tests below.
"""

from fractions import Fraction as Q
from math import ceil, floor, isqrt

if __package__:
    from .directions import dot
    from .moment import round_fractional
    from .pipage import parameters, round_cover, CertificateFailure
    from .reduction import reduce
else:
    from directions import dot
    from moment import round_fractional
    from pipage import parameters, round_cover, CertificateFailure
    from reduction import reduce


def _vector(values):
    result = []
    for a in values:
        if not isinstance(a, (int, Q)):
            raise TypeError("use integers or Fraction values")
        result.append(Q(a))
    return tuple(result)


def _check(ok, message):
    if not ok:
        raise AssertionError(message)


def _verify(A, b, c, x, k, t, z):
    _check(len(z) == len(x) and all(type(a) is int and a >= 0 for a in z),
           "invalid integer cover")
    _check(all(a == 0 or v > 0 for a, v in zip(z, x)), "support increased")
    _check(all(dot(row, z) >= d for row, d in zip(A, b)), "uncovered row")
    _check(k*dot(c, z) <= t*dot(c, x), "cost bound violated")


def _finish(A, c, g, y):
    # A step clipped by the box may have left a one outside the live set.
    z = [a + floor(v) for a, v in zip(g, y, strict=True)]
    live = [j for j, v in enumerate(y) if 0 < v < 1]
    if live:
        M = [[row[j] for j in live] for row in A]
        bits = round_fractional(M, [y[j] for j in live], [c[j] for j in live])
        for j, bit in zip(live, bits, strict=True):
            z[j] += bit
    return tuple(z)


def cover(A, b, c, x, k, *, search_to=None):
    """Return an integer tuple in the original column order.

    Supply a nonempty m-row matrix in [0, 1], b >= k, c >= 0, and feasible
    x >= 0 with at most m positive coordinates. Entries are integers or
    Fraction values. k is a positive integer. For the optimum-relative
    guarantee, supply a basic LP optimum.

    Outside the h >= 1000 regime, optionally try the first certified
    pipage multiplier t/k for k+2 <= t <= search_to. Keep the cheapest
    of the guaranteed candidate, rounding x up, and any such shortcut.
    """
    if type(k) is not int or k < 1:
        raise ValueError("expected a positive integer k")
    if search_to is not None and (type(search_to) is not int or search_to < k+2):
        raise ValueError("expected an integer search_to >= k+2")
    A, b, c, x = tuple(map(_vector, A)), _vector(b), _vector(c), _vector(x)
    m, n = len(A), len(x)
    if not m or len(b) != m or len(c) != n or any(len(row) != n for row in A):
        raise ValueError("inconsistent dimensions or empty row set")
    if any(not 0 <= a <= 1 for row in A for a in row):
        raise ValueError("expected 0 <= A <= 1")
    if any(a < 0 for a in c+x) or any(d < k for d in b):
        raise ValueError("expected c, x >= 0 and b >= k")
    if sum(a > 0 for a in x) > m or any(dot(row, x) < d for row, d in zip(A, b)):
        raise ValueError("x must be feasible with support at most m")

    h, _, t = parameters(m, k) if k <= m else (0, 0, None)
    if h < 1000:
        t = k + 2048*(1 + isqrt(m-1))
        scaled = tuple(Q(t, k)*v for v in x)
        g = tuple(map(floor, scaled))
        y = tuple(v-a for v, a in zip(scaled, g))
        guaranteed = _finish(A, c, g, y)
    elif k <= (1 << 40)*h*h:
        guaranteed = round_cover(A, b, c, x, k, t=t).z
    else:
        s = k + isqrt(k//h)
        R = k//((1 << 38)*h*h)
        g, y = reduce(A, b, c, x, k, h, t, s, R)
        guaranteed = _finish(A, c, g, y)

    _verify(A, b, c, x, k, t, guaranteed)
    candidates = [tuple(map(ceil, x)), guaranteed]
    if h < 1000 and search_to is not None:
        # At t = k+m+1, flooring loses at most m in each row, so g
        # already covers (k+1)b/k. No larger t need ever be examined.
        try:
            extra = round_cover(A, b, c, x, k, search_to=min(search_to, k+m+1))
        except CertificateFailure:
            pass
        else:
            _verify(A, b, c, x, k, extra.t, extra.z)
            candidates.append(extra.z)
    z = min(candidates, key=lambda v: dot(c, v))
    _verify(A, b, c, x, k, t, z)
    return z


def _tests():
    A = [[int(i != j) for j in range(12)] for i in range(12)]
    args = A, [1]*12, [1]*12, [Q(1, 11)]*12, 1
    plain = cover(*args)
    _check(plain == (1,)*12 and cover(*args, search_to=5) == plain,
           "upward comparison or failed optional search")
    z = cover(*args, search_to=8)
    _check(z == (1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0)
           and cover(*args, search_to=2**512) == z, "pipage comparison")
    print("12 rows, unit costs. Upward cost", sum(plain), "with pipage", sum(z))

    # k > m, wide input, nonuniform costs, rational demands and zeros.
    k = 2**521 + 1
    A = [[0, Q(1, 2), 0, 1], [1, 0, 0, Q(1, 3)]]
    b = [k+Q(1, 5), k+Q(1, 10)]
    x = [0, 0, 0, 3*b[1]]
    args = A, b, [0, 1, 1, Q(1, 9)], x, k
    _check(cover(*args, search_to=k+3) == (0, 0, 0, 3*k+1), "large k")
    _check(cover([[1]], [1], [0], [1], 1) == (1,), "empty live set or free cost")
    print("522-bit k > m, zero support entries, rational costs and demands, empty live set")

    # Exercise the complete reduction and final rounding at synthetic
    # parameters. See reduction.py for the independent endpoint formula.
    m, k, h, t, s, R = 20, 1, 1, 4, 2, 4
    delta = Q(1, m**10)
    A = [[1]*17+[0]*4, [1]*3+[0]*14+[Q(1, 2), 0, 0, 0]]
    A += [[0]*17+[1, 0, 0, 0]]*(m-2)
    b, c = [Q(9, 8)]+[1]*(m-1), [1]*21
    x = [(1-Q(24, 17)*delta)/4, (1-2*delta)/4] + [Q(3, 16)]*15 + [1, 0, 0, 0]
    g, y = reduce(A, b, c, x, k, h, t, s, R, max_steps=5)
    _check(sum(0 < v < 1 for v in y) == 15, "unexpected reduction")
    z = _finish(A, c, g, y)
    _verify(A, b, c, x, k, t, z)
    _check(z[:2] == (1, 1) and z[17:] == (4, 0, 0, 0) and sum(z) == 14,
           "reduction and final rounding")
    print("Synthetic product reduction then final rounding, 17 to 15 to 0 fractions, cost", sum(z))

    invalid = [
        (ValueError, [], [], [], [], 1, None),
        (ValueError, [[1], [1, 1]], [1, 1], [1], [1], 1, None),
        (ValueError, [[1]], [0], [1], [1], 1, None),
        (ValueError, [[2]], [1], [1], [1], 1, None),
        (ValueError, [[1]], [1], [-1], [1], 1, None),
        (ValueError, [[1]], [1], [1], [-1], 1, None),
        (ValueError, [[1]], [1], [1], [Q(9, 10)], 1, None),
        (ValueError, [[1, 1]], [1], [1, 1], [1, 1], 1, None),
        (ValueError, [[1]], [1], [1], [1], 0, None),
        (ValueError, [[1]], [1], [1], [1], 1, 2),
        (TypeError, [[1]], [1], [1], [1.0], 1, None),
    ]
    for exception, A, b, c, x, k, stop in invalid:
        try:
            cover(A, b, c, x, k, search_to=stop)
        except exception:
            continue
        raise AssertionError("accepted invalid input")
    print("Rejected invalid inputs", len(invalid))
    print("PASS (finite tests only)")


if __name__ == "__main__":
    _tests()

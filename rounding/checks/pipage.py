"""Exact reference for preprocessing and the small-demand pipage step.

Use Python 3.10+ with integer or fractions.Fraction data. For example,

    from fractions import Fraction
    from pipage import round_cover
    A = [[int(i != j) for j in range(12)] for i in range(12)]
    result = round_cover(A, [1]*12, range(1, 13), [Fraction(1, 11)]*12, 1, t=8)
    print(result.z, result.initial)

The caller supplies a feasible x with at most m positive coordinates. No LP
solver, large-demand descent or discrepancy rounding is included. The cost
bound is relative to the supplied x. The paper guarantees the harmonic
choice in this branch for h >= 1000 and k <= 2**40 * h**2. All examples
here are finite instance checks outside that guarantee. A failed certificate
says nothing about whether a cover exists at that cost. Run this file
directly for deterministic tests.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil, floor, prod
from random import Random


def _positive_integer(v):
    return type(v) is int and v > 0


def parameters(m, k):
    """Return (h, ell, t) for 1 <= k <= m using exact harmonic sums."""
    if not (_positive_integer(m) and _positive_integer(k) and k <= m):
        raise ValueError("parameters requires integers 1 <= k <= m")
    h = floor(sum(Q(1, j) for j in range(k + 1, m + 1)))
    ell = floor(sum(Q(1, j) for j in range(2, h + 1)))
    rate = Q(0)
    for t in range(k + 1, m + 1):
        rate += Q(t - k, t)  # t - k - k * sum_{j=k+1}^t 1/j
        if rate > h + 2 * ell + 80:
            return h, ell, t - 1
    return h, ell, m


@dataclass(frozen=True)
class Rounding:
    z: tuple[int, ...]
    t: int
    initial: Q
    before_drop: Q
    moves: int
    dropped: bool


class CertificateFailure(ValueError):
    """The attempted t was too small or its initial potential was >= 1."""

    def __init__(self, t, potential):
        self.t = t
        self.potential = potential
        reason = "t <= k+1" if potential is None else "initial F >= 1"
        super().__init__(f"No certificate at t={t} ({reason})")


def _vector(v):
    result = []
    for q in v:
        if not isinstance(q, (int, Q)):
            raise TypeError("use integers or Fraction values")
        result.append(Q(q))
    return tuple(result)


def _dot(a, b):
    return sum((u * v for u, v in zip(a, b, strict=True)), Q(0))


def _check(ok, description):
    if not ok:
        raise AssertionError(description)


def _prepare(A, b, x, k, t):
    s = k + 1
    scaled = [Q(t, k) * v for v in x]
    g = [floor(v) for v in scaled]
    y = [v - w for v, w in zip(scaled, g)]
    q = Q(t - s, t)
    coefficients, terms = [], []
    for row, demand in zip(A, b):
        d = Q(s, k) * demand - _dot(row, g)
        if d <= 0:
            continue
        a = tuple(q * v for v in row)
        coefficients.append(a)
        terms.append(Q(t, s) ** ceil(d) * prod(1 - u*v for u, v in zip(a, y)))
    return g, y, coefficients, terms


def _pipage(g, y, coefficients, terms, c, t):
    """Modify y in place up to, but excluding, the final downward rounding."""
    initial = current = sum(terms, Q(0))
    live = [j for j, v in enumerate(y) if 0 < v < 1]
    moves = 0

    def endpoint(di, dj):
        # A zero component leaves that coordinate unchanged. All row factors
        # are at least (k+1)/t, so replacing two factors by division is exact.
        step = min(((1 if d > 0 else 0) - y[p]) / d
                   for p, d in ((i, di), (j, dj)) if d)
        u, v = y[i] + step*di, y[j] + step*dj
        values = [w * (1 - a[i]*u) / (1 - a[i]*y[i])
                    * (1 - a[j]*v) / (1 - a[j]*y[j])
                  for w, a in zip(terms, coefficients)]
        return sum(values, Q(0)), u, v, values

    while len(live) >= 2:
        i, j = live[:2]
        # With a free coordinate, move only that coordinate (the first if
        # both are free). Otherwise use opposite signs to preserve cost.
        di, dj = (c[j], -c[i]) if c[i] or c[j] else (Q(1), Q(0))
        plus, minus = endpoint(di, dj), endpoint(-di, -dj)
        best, u, v, terms = plus if plus[0] <= minus[0] else minus
        _check(best <= current, "potential increased")
        _check(c[i]*(u - y[i]) + c[j]*(v - y[j]) == 0, "cost changed")
        _check(0 <= u <= 1 and 0 <= v <= 1 and (u in (0, 1) or v in (0, 1)),
               "invalid cube endpoint")
        y[i], y[j], current = u, v, best
        live = [p for p in live if 0 < y[p] < 1]
        moves += 1

    # The certificate is used BEFORE dropping the possible final fraction.
    # This last operation can increase F, but loses less than one in each row.
    z = tuple(w + floor(v) for w, v in zip(g, y))
    return Rounding(z, t, initial, current, moves, bool(live))


def round_cover(A, b, c, x, k, *, t=None, search_to=None):
    """Return a verified integer cover with cost <= (t/k) times the cost of x.

    Default to parameters(m, k). Alternatively specify t > k+1, or try all
    integers from k+2 through search_to and use the first with F < 1.
    On failure, CertificateFailure carries the last t and its potential.
    """
    if not _positive_integer(k):
        raise ValueError("k must be a positive integer")
    A, b, c, x = tuple(map(_vector, A)), _vector(b), _vector(c), _vector(x)
    m, n = len(A), len(x)
    if not m or len(b) != m or len(c) != n or any(len(row) != n for row in A):
        raise ValueError("inconsistent dimensions or empty row set")
    if any(not 0 <= a <= 1 for row in A for a in row):
        raise ValueError("expected 0 <= A <= 1")
    if any(v < 0 for v in c + x) or any(d < k for d in b):
        raise ValueError("expected c, x >= 0 and b >= k")
    if sum(v > 0 for v in x) > m or any(_dot(r, x) < d for r, d in zip(A, b)):
        raise ValueError("x must be feasible with support at most m")

    if search_to is not None:
        if t is not None or not _positive_integer(search_to) or search_to <= k + 1:
            raise ValueError("use search_to >= k+2 without t")
        candidates = range(k + 2, search_to + 1)
    else:
        if t is None:
            if k > m:
                raise ValueError("supply t or search_to for k > m")
            t = parameters(m, k)[2]
            if t <= k + 1:
                raise CertificateFailure(t, None)
        if not _positive_integer(t) or t <= k + 1:
            raise ValueError("expected an integer t >= k+2")
        candidates = (t,)

    for t in candidates:
        g, y, coefficients, terms = _prepare(A, b, x, k, t)
        potential = sum(terms, Q(0))
        if potential < 1:
            break
    else:
        raise CertificateFailure(t, potential)

    result = _pipage(g, y, coefficients, terms, c, t)
    # Recompute from the original rows, independently of the cached updates.
    s, direct = k + 1, Q(0)
    for row, demand in zip(A, b):
        d = Q(s, k) * demand - _dot(row, g)
        _check(_dot(row, y) >= d, "insufficient slack before final rounding")
        if d > 0:
            direct += Q(t, s)**ceil(d) * prod(
                1 - Q(t - s, t)*a*v for a, v in zip(row, y))
    _check(direct == result.before_drop < 1, "potential mismatch")
    z = result.z
    _check(all(type(v) is int and v >= 0 for v in z), "nonintegral or negative z")
    _check(k * _dot(c, z) <= t * _dot(c, x), "cost bound failed")
    _check(all(_dot(r, z) >= d for r, d in zip(A, b)), "uncovered row")
    return result


def _tests():
    for m, k, expected in ((1, 1, (0, 0, 1)), (12, 1, (2, 0, 12)),
                           (100, 1, (4, 1, 91)), (1000, 2, (5, 1, 96)),
                           (400, 37, (2, 0, 176))):
        _check(parameters(m, k) == expected, "incorrect harmonic parameters")
    # Exercise the harmonic choice with positive potential and many fractions.
    A = [[0] + [1]*99] + [[1] + [0]*99]*99
    r = round_cover(A, [1]*100, [1]*100, [1] + [Q(1, 99)]*99, 1)
    _check(r.t == 91 and r.initial == Q(91, 2)**2 * Q(10, 99)**99, "default")
    print("Harmonic parameter checks 5. Default example t", r.t, "moves", r.moves)

    A = [[int(i != j) for j in range(12)] for i in range(12)]
    c = tuple(range(1, 13))
    r = round_cover(A, [1]*12, c, [Q(1, 11)]*12, 1, t=8)
    _check(r.initial == 12*16*Q(5, 11)**11 and r.before_drop < r.initial,
           "binary potential")
    print("Binary example t", r.t, "initial F", r.initial, "moves", r.moves,
          "dropped", r.dropped, "cost", _dot(c, r.z), "z", r.z)

    # One live row type (twice) with F exactly 1. The remaining rows are
    # already covered by g. Tiny signed perturbations straddle the strict test.
    A = [[0] + [1]*6]*2 + [[1] + [0]*6]*5
    eps = Q(1, 2**1024 + 123)
    c = [0, 0, 0, 2, 3, eps, 1]
    x = [1] + [Q(1, 4)]*5 + [Q(139, 2187)]
    for offset in (-eps, Q(0), eps):
        v = x[:-1] + [x[-1] + offset]
        expected = 1 - 2*Q(3, 2)**2 * Q(3, 4)**5 * offset
        try:
            r = round_cover(A, [1]*7, c, v, 1, t=3)
        except CertificateFailure as e:
            _check(offset <= 0 and e.potential == expected, "strict rejection")
        else:
            _check(offset > 0 and r.initial == expected and r.moves > 0,
                   "strict acceptance")
    r = round_cover(A, [1]*7, c, x, 1, search_to=8)
    _check(r.t == 4 and r.initial == 0, "first certified t")
    print("Boundary tests F > 1, F = 1, F < 1 with 1025-bit denominator. First certified t", r.t)

    # Mixed residuals, inactive rows, nonintegral demands, and n > m.
    A = [[Q(i % 5, 4)] + [int(i % 12 != j) for j in range(12)] + [1, 0]
         for i in range(13)]
    b = [1 if a[0] == 1 else 1 + a[0]/8 for a in A]
    x = [Q(1, 4)] + [Q(1, 11)]*12 + [0, 0]
    r = round_cover(A, b, [0]*15, x, 1, t=8)
    _check(r.initial == (9*16 + 2*4)*Q(5, 11)**11 and r.z[-2:] == (0, 0),
           "rational residuals and zero cost")
    print("Rational example with all costs zero. Initial F", r.initial, "moves", r.moves)
    r = round_cover([[1]], [7], [3], [7], 7, t=9)
    _check(r.z == (9,) and not r.dropped and r.moves == 0, "manual k > m")
    for exception, args, kwargs in (
        (CertificateFailure, ([[1]], [1], [1], [1], 1), {}),
        (CertificateFailure, (A, b, [0]*15, x, 1), {"search_to": 3}),
        (ValueError, ([[1, 1]], [1], [1, 1], [1, 1], 1), {"t": 3}),
        (ValueError, ([[1]], [2], [0], [1], 1), {"t": 3}),
        (ValueError, ([[1]], [1], [-1], [1], 1), {"t": 3}),
        (ValueError, ([[2]], [1], [1], [1], 1), {"t": 3}),
        (ValueError, ([[1]], [1], [1], [1], 1), {"t": 2}),
        (TypeError, ([[1]], [1], [1], [1.0], 1), {"t": 3}),
    ):
        try:
            round_cover(*args, **kwargs)
        except exception as e:
            _check(type(e) is exception, "wrong failure type")
        else:
            raise AssertionError("expected rejection")
    print("Manual k > m check, 2 certificate failures, 6 invalid inputs")

    rng = Random(193)
    for trial in range(50):
        k = 1 + trial % 5
        A = []
        for _ in range(22):
            row = [Q(rng.randrange(8, 11), 10) for _ in range(22)]
            for j in rng.sample(range(22), 2):
                row[j] = Q(0)
            A.append(row)
        x = [Q(k * rng.randrange(100, 111), 1600) for _ in range(22)]
        b = [min(_dot(row, x), k + Q(rng.randrange(3), 100)) for row in A]
        c = [Q(rng.randrange(8), rng.randrange(1, 13)) for _ in x]
        r = round_cover(A, b, c, x, k, t=14)
        _check(0 < r.before_drop <= r.initial < 1 and 11 <= r.moves <= 21,
               "seeded case")
    print("Seeded rational tests with positive potential and at least 11 moves each 50")
    print("PASS")


if __name__ == "__main__":
    _tests()

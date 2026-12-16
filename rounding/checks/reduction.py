"""Exact product-potential reduction from upper.tex and descent.tex.

Run directly for synthetic finite checks. The theorem's large-demand
parameters are far beyond these tests. Integer and Fraction data only.
"""

from fractions import Fraction as Q
from math import ceil, floor, prod

if __package__:
    from .directions import direction, dot, projection, step
else:
    from directions import direction, dot, projection, step


def _vector(values):
    out = []
    for a in values:
        if not isinstance(a, (int, Q)):
            raise TypeError("use integers or Fraction values")
        out.append(Q(a))
    return tuple(out)


def _check(ok, message):
    if not ok:
        raise AssertionError(message)


def _descend(y, rows, cost, m, h, t, s, R, max_steps):
    """Rows are (normal, residual demand) pairs with positive residual."""
    q, weight = Q(t-s, t), Q(R, 64*h)
    delta, threshold = Q(1, m**10), Q(1, m*m)
    factors = [(Q(t, s)**ceil(d), tuple(q*a for a in row)) for row, d in rows]

    def state(z):
        slack = [dot(row, z)-d for row, d in rows]
        _check(all(r >= 0 for r in slack), "infeasible retained row")
        terms = []
        for prefactor, coeff in factors:
            f = [1-a*r for a, r in zip(coeff, z)]
            terms.append((prefactor*prod(f), [a/b for a, b in zip(coeff, f)]))
        return slack, terms, sum(r*(1-r) for r in z)

    slack, terms, V = state(y)
    steps = 0
    previous = None
    limit = 4*m**23 + 3*m
    if max_steps is not None:
        limit = min(limit, max_steps)
    while sum(0 < a < 1 for a in y) >= 4*R:
        if steps >= limit:
            raise RuntimeError(f"product reduction exhausted its limit of {limit} steps")
        active = [row for (row, _), r in zip(rows, slack) if r == 0]
        # Fixed unit normals in projection give the free-coordinate
        # projector padded by zeros. Axes are tried in original order.
        # Both sets of equalities only grow. Their sizes identify changes.
        counts = sum(a in (0, 1) for a in y), len(active)
        if counts != previous:
            P = [v for v in projection(y, [cost] + active) if any(v)]
            previous = counts

        def derivatives(v):
            dv = (sum(v)-2*dot(y, v))/(R+V)
            first = weight*dv
            second = -weight*(2*dot(v, v)/(R+V) + dv*dv)
            for F_i, a in terms:
                av = dot(a, v)
                first -= F_i*av
                second += F_i*(av*av-sum((u*w)**2 for u, w in zip(a, v)))
            return first, second

        try:
            v = direction(P, derivatives, threshold)
        except ValueError as exc:
            raise RuntimeError(f"no eligible product direction after {steps} steps") from exc

        dt, z = step(y, v, delta, [(row, r) for (row, _), r in zip(rows, slack)])
        remaining, updated, W = state(z)
        _check(dot(cost, y) == dot(cost, z), "cost changed")
        _check(all(b == 0 for a, b in zip(slack, remaining) if a == 0),
               "a tight row moved")
        if dt < delta:
            box = any(0 < a < 1 and b in (0, 1) for a, b in zip(y, z))
            row_hit = any(a > 0 and b == 0 for a, b in zip(slack, remaining))
            _check(box or row_hit, "clipped step without a new equality")

        # For w > -1 the cubic Taylor polynomial bounds log(1+w)
        # from above by the sign of its fourth derivative. Since
        # |w| <= m*dt/R <= 1/2, its weighted error is at most
        # 4*weight*(m*dt/R)^4 < dt^2/(4*m^2) for m >= 4R.
        w = (W-V)/(R+V)
        change = sum(u[0]-a[0] for u, a in zip(updated, terms))
        if change + weight*(w-w*w/2+w**3/3) >= 0:
            raise RuntimeError(f"could not certify product descent at step {steps+1}")
        y, slack, terms, V = z, remaining, updated, W
        steps += 1
    return tuple(y)


def reduce(A, b, c, x, k, h, t, s, R, *, max_steps=None):
    """Return (g, y) in original column order with fewer than 4R fractions.

    The caller supplies feasible x with at most m positive coordinates and
    the chosen parameters. This routine does not check the asymptotic
    parameter selection. It raises RuntimeError if reduction fails, including
    on exhaustion of an optional step budget. No final rounding is applied.
    """
    if any(type(a) is not int or a <= 0 for a in (k, h, t, s, R)) or not k < s < t:
        raise ValueError("expected positive integer parameters with k < s < t")
    if max_steps is not None and (type(max_steps) is not int or max_steps < 0):
        raise ValueError("max_steps must be a nonnegative integer or None")
    A, b, c, x = tuple(map(_vector, A)), _vector(b), _vector(c), _vector(x)
    m, n = len(A), len(x)
    if not m or len(b) != m or len(c) != n or any(len(row) != n for row in A):
        raise ValueError("inconsistent dimensions or empty row set")
    if any(not 0 <= a <= 1 for row in A for a in row):
        raise ValueError("expected 0 <= A <= 1")
    if any(a < 0 for a in c+x) or any(d < k for d in b):
        raise ValueError("expected c, x >= 0 and b >= k")
    support = [j for j, a in enumerate(x) if a]
    if len(support) > m or any(dot(row, x) < d for row, d in zip(A, b)):
        raise ValueError("x must be feasible with support at most m")

    scaled = tuple(Q(t, k)*v for v in x)
    g = tuple(map(floor, scaled))
    y0 = tuple(scaled[j]-g[j] for j in support)
    rows = []
    for row, demand in zip(A, b):
        d = Q(s, k)*demand - dot(row, g)
        if d > 0:
            _check(d <= m, "residual exceeds support bound")
            rows.append((tuple(row[j] for j in support), d))
    costs = tuple(c[j] for j in support)
    reduced = _descend(y0, rows, costs, m, h, t, s, R, max_steps)
    y = [Q(0)]*n
    for j, a in zip(support, reduced, strict=True):
        y[j] = a
    point = tuple(a+u for a, u in zip(g, y))
    _check(all(0 <= a <= 1 for a in y) and sum(0 < a < 1 for a in y) < 4*R,
           "invalid reduced point")
    _check(k*dot(c, point) == t*dot(c, x), "scaled cost mismatch")
    _check(all(k*dot(row, point) >= s*d for row, d in zip(A, b)),
           "insufficient coverage after reduction")
    return g, tuple(y)


def _tests():
    # A feasible, sparse example at synthetic parameters. The two leading
    # coordinates hit 1 in sequence. Each intervening move preserves the
    # sum of free coordinates, so the final point can be computed directly.
    m, k, h, t, s, R = 20, 1, 1, 4, 2, 4
    delta = Q(1, m**10)
    A = [[1]*17+[0]*4, [1]*3+[0]*14+[Q(1, 2), 0, 0, 0]]
    A += [[0]*17+[1, 0, 0, 0]]*(m-2)
    b, c = [Q(9, 8)]+[1]*(m-1), [1]*21
    deficits = (Q(24, 17)*delta, 2*delta)
    x = [(1-a)/4 for a in deficits] + [Q(3, 16)]*15 + [1, 0, 0, 0]
    args = A, b, c, x, k, h, t, s, R
    g, y = reduce(*args, max_steps=5)
    _check(g == (0,)*17 + (4, 0, 0, 0), "floor split")
    _check(y == (1, 1)+(Q(3, 4)-sum(deficits)/15,)*15+(0,)*4, "wrong endpoint")
    try:
        reduce(*args, max_steps=4)
    except RuntimeError as exc:
        _check("exhausted" in str(exc), "wrong step-limit error")
    else:
        raise AssertionError("returned an unfinished reduction")
    print("Synthetic feasible reduction: 17 to 15 fractions, 3 full and 2 box steps")
    print("Positive, zero and negative residuals, sparse support, step limit checked")

    # At initialization every retained row has slack >= (t-s)*b_i/k >= 1.
    # A separate local state brings a row close enough to clip in one step.
    y0 = (1-delta/2,)+(Q(1, 2),)*15
    row = (Q(0), Q(1, 128))+(Q(0),)*14
    rhs = (Q(1, 2)-delta/32)/128
    y = _descend(y0, [(row, rhs)], (Q(1),)*16, m, h, t, s, R, 2)
    _check(dot(row, y) == rhs and y[0] == 1, "row clipping then box clipping")
    print("Synthetic local state: row clipped and held tight through the next box step")

    # The projected first axis is (1/5,-2/5,0,...). The sign must
    # reverse to hit both endpoints at the same tiny parameter 5/D.
    D = 2**521-1
    eps = Q(1, D)
    x = [(D+eps)/4, (1-2*eps)/4]+[Q(1, 8)]*14
    g, y = reduce([[1]+[0]*15]*m, [Q(D, 4)]*m, [2, 1]+[0]*14,
                  x, k, h, t, s, R, max_steps=1)
    _check(g == (D,)+(0,)*15 and y == (0, 1)+(Q(1, 2),)*14,
           "wrong sign or simultaneous clipping")
    print("All rows omitted, 521-bit floor, reversed direction, simultaneous endpoints")

    small = [[1]*4]*4, [1]*4, [0]*4
    x = [Q(3, 8)]*3+[1]
    _check(reduce(*small, x, 1, 1, 4, 2, 1, max_steps=0) ==
           ((1, 1, 1, 4), (Q(1, 2),)*3+(0,)), "4R-1 boundary")
    try:
        reduce(*small, [Q(3, 8)]*4, 1, 100, 4, 2, 1, max_steps=1)
    except RuntimeError as exc:
        _check("no eligible" in str(exc), "wrong direction failure")
    else:
        raise AssertionError("missing direction accepted at 4R")
    print("Synthetic boundary: 4R-1 needs no steps, 4R rejects missing direction")
    print("PASS (exact synthetic checks only)")


if __name__ == "__main__":
    _tests()

"""Exact local tests for the two descent arguments, not asymptotic tests."""
from fractions import Fraction as Q
from math import ceil, isqrt, prod

D = 2**127 - 1


def check(test):
    if not test:
        raise ValueError("exact check failed")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def shift(x, t, v):
    return [a+t*b for a, b in zip(x, v, strict=True)]


def axes(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def projection(x, normals):
    """Rational Gram-Schmidt, with fixed coordinates included as normals."""
    E = axes(len(x))
    C = normals + [e for e, a in zip(E, x) if a in (0, 1)]
    basis = []

    def project(v):
        for b in basis:
            v = shift(v, -dot(v, b)/dot(b, b), b)
        return v

    for w in C:
        u = project(w)
        if any(u):
            basis.append(u)
    P = [project(e) for e in E]
    check(all(dot(w, v) == 0 for v in P for w in C))
    check(all(dot(u, v) == u[j] for u in P for j, v in enumerate(P)))
    check(sum(row[i] for i, row in enumerate(P)) == len(x)-len(basis))
    return P


def direction(P, derivatives, threshold):
    for v in P:
        slope, curvature = derivatives(v)
        if curvature <= -threshold:
            if slope > 0:
                v = [-a for a in v]
            check(derivatives(v) == (-abs(slope), curvature))
            return v
    raise ValueError("missing descent direction")


def step(x, v, limit, rows=()):
    """Clip at the first box endpoint or covering inequality."""
    bounds = [(Q(b > 0)-a)/b for a, b in zip(x, v) if b]
    bounds += [slack/(-dot(row, v)) for row, slack in rows if dot(row, v) < 0]
    t = min([limit]+bounds)
    y = shift(x, t, v)
    check(t > 0 and all(0 <= a <= 1 for a in y))
    check(all(b == a for a, b in zip(x, y) if a in (0, 1)))
    return t, y


def expand(factors):
    """Independently multiply polynomials mod X^3, returning f, f', f'' at 0."""
    a, b, c = Q(1), Q(0), Q(0)
    for u, v, w in factors:
        a, b, c = a*u, b*u+a*v, c*u+b*v+a*w
    return a, b, 2*c


def moment(x0, A, cost):
    n, m = len(x0), len(A)
    p = ((8*m-1)//n).bit_length()
    check(n >= 8 and 2**(p-1)*n < 8*m <= 2**p*n)
    T2 = 256*n*p
    limit = Q(1, n*(1+isqrt(p-1)))
    x = x0
    frozen = set()
    full = clipped = 0

    def scores(y):
        d = [dot(row, y)-dot(row, x0) for row in A]
        u = [1+a*a/T2 for a in d]
        return d, u, sum(a**p for a in u)

    while 2*sum(0 < a < 1 for a in x) > n:
        d, u, F = scores(x)
        frozen.update(i for i, a in enumerate(u) if a**p >= 8**p)
        P = projection(x, [cost]+[A[i] for i in sorted(frozen)])
        # Differentiate the log of the sum, then subtract the quadratic.
        def derivatives(v):
            first = second = Q(0)
            for a, b, row in zip(d, u, A):
                r = dot(row, v)
                f = 2*a*r/T2
                first += p*b**(p-1)*f
                second += p*b**(p-2)*((p-1)*f*f + b*2*r*r/T2)
            return (first/F-2*Q(p, n)*dot(x, v),
                    second/F-(first/F)**2-2*Q(p, n)*dot(v, v))

        v = direction(P, derivatives, Q(p, 4*n))
        coeffs = [expand([(b, 2*a*r/T2, r*r/T2)]*p)
                  for a, b, r in zip(d, u, (dot(row, v) for row in A))]
        val, df, ddf = map(sum, zip(*coeffs))
        check(val == F and derivatives(v) == (
            df/F-Q(2*p, n)*dot(x, v),
            ddf/F-(df/F)**2-Q(2*p, n)*dot(v, v)))
        t, y = step(x, v, limit)
        d2, _, G = scores(y)
        check(dot(cost, y) == dot(cost, x0))
        check(all(d2[i] == d[i] for i in frozen))
        check(d2 == shift(d, t, [dot(row, v) for row in A]))
        # log(G/F) <= G/F - 1 gives an exact upper bound on objective change.
        check(G/F-1-Q(p, n)*(dot(y, y)-dot(x, x)) <= -Q(p, 16*n)*t*t)
        if t < limit:
            check(any(0 < a < 1 and b in (0, 1) for a, b in zip(x, y)))
            clipped += 1
        else:
            full += 1
        check(full+clipped < 1000)
        x = y
    check(full and clipped)
    print(f"Moment n={n} m={m} p={p}: {full} full, {clipped} clipped,"
          f" {sum(a in (0, 1) for a in x)} coordinates fixed")


def covering():
    # Synthetic local state. Two nearly active constraints and a high-
    # denominator coordinate exercise two different clipping mechanisms.
    m = n = 14
    R, h, s, t = 3, 2, 4, 5
    q, weight = 1-Q(s, t), Q(R, 64*h)
    cost = [Q(1)]*n
    g = [4]*n
    x0 = [Q(4, 5), 1-Q(1, D)]+[Q(1, 2)]*(n-2)
    A = [[Q(j < 5) for j in range(n)], [Q(63, 64)]+[Q(1)]*(n-1)]
    A += [[Q(1) if j < 5 else Q(1+(i*j)%5, 5) for j in range(n)]
          for i in range(2, m)]
    rho = [(dot(row, g)+dot(row, x0)-delta)/s
           for row, delta in zip(A[:2], [0, Q(1, 64*D)])]+[Q(1)]*(m-2)
    rhs = [s*b-dot(row, g) for row, b in zip(A, rho)]
    pref = [Q(t, s)**ceil(r) for r in rhs]
    check(min(rho) >= 1 and min(rhs) < 0 < max(rhs))

    def values(y):
        f = [p*prod(1-q*a*b for a, b in zip(row, y)) for p, row in zip(pref, A)]
        return f, sum(a*(1-a) for a in y)

    x = x0
    for event in ("row", "box", "full"):
        slack = [dot(row, x)-r for row, r in zip(A, rhs)]
        tight = [i for i, z in enumerate(slack) if z == 0]
        f, V = values(x)
        check(all(f[i] >= 1 for i in tight) and sum(f) < R)
        check(sum(0 < b < 1 for b in x) >= 4*R)
        P = projection(x, [cost]+[A[i] for i in tight])
        a = [[q*b/(1-q*b*c) for b, c in zip(row, x)] for row in A]
        def derivatives(v):
            dv = dot([1-2*b for b in x], v)
            first = weight*dv/(R+V)
            second = -weight*(2*dot(v, v)/(R+V)+(dv/(R+V))**2)
            for row, z in zip(a, f):
                first -= z*dot(row, v)
                second += z*(dot(row, v)**2-sum((b*c)**2 for b, c in zip(row, v)))
            return first, second

        v = direction(P, derivatives, Q(1, m*m))
        # Directly multiply the affine factors, without using a_ij.
        coeffs = [expand([(p, 0, 0)]+[(1-q*b*c, -q*b*r, 0)
                                      for b, c, r in zip(row, x, v)])
                  for p, row in zip(pref, A)]
        val, df, ddf = map(sum, zip(*coeffs))
        dv = sum(v)-2*dot(x, v)
        check(val == sum(f) and derivatives(v) == (
            df+weight*dv/(R+V),
            ddf-weight*(2*dot(v, v)/(R+V)+(dv/(R+V))**2)))
        limit = Q(1, m**10)
        dt, y = step(x, v, limit, zip(A, slack))
        Fnew, W = values(y)
        check(W == V+dt*dv-dt*dt*dot(v, v) and dot(cost, y) == dot(cost, x0))
        remaining = [dot(row, shift(g, 1, y))-s*b for row, b in zip(A, rho)]
        check(min(remaining) >= 0 and all(remaining[i] == 0 for i in tight))
        check(sum(Fnew)-sum(f)+weight*(W-V)/(R+V) <= -dt*dt/(4*m*m))
        hit_row = any(a > 0 and b == 0 for a, b in zip(slack, remaining))
        hit_box = any(0 < a < 1 and b in (0, 1) for a, b in zip(x, y))
        check((hit_row, hit_box, dt == limit) == (event == "row", event == "box", event == "full"))
        x = y
        print(f"Product n={n} m={m}: {event} step, length {dt}")


if __name__ == "__main__":
    for n, m in [(8, 9), (10, 10)]:
        x = [1-Q(1, D)] + [Q(2+(j*5)%7, 10) for j in range(1, n)]
        rows = [[Q((3*i+5*j+i*j)%11, 10) for j in range(n)] for i in range(m)]
        moment(x, rows, [Q(1+(j*7)%3) for j in range(n)])
    covering()
    print("PASS (exact local checks only)")

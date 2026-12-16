"""Finite checks of the near-balance proofs. Python 3.10+, standard library.
Run without -O. No calculation here certifies an asymptotic assertion.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb, e, exp, floor, log, factorial, lcm
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions.")


def weights(q):
    """Return the integer vector and signed equations, x_0 first and z last."""
    assert q >= 2
    b = 2
    while b**b <= q:
        b *= 2
    d = []
    rem = q
    while rem:
        rem, digit = divmod(rem, b)
        d.append(digit)
    l = len(d)
    x = [b**i for i in range(l)]
    rows = []
    w = x.copy()
    if l > 1:
        U = [[(-1)**((i & j).bit_count()) for j in range(l-1)] for i in range(b)]
        for i, row in enumerate(U):
            w.append(sum(c*v for c, v in zip(row, x)))
            rows.append({l+i: -1, **dict(enumerate(row))})
        for i in range(l-1):
            rows.append({i+1: -1, **{l+j: U[j][i] for j in range(b)}})
    begin = len(w)
    for j in range(1, max(d)+1):
        terms = {i: 1 for i, digit in enumerate(d) if digit >= j}
        rows.append({len(w): -1, **terms})
        w.append(sum(x[i] for i in terms))
    rows.append({len(w): -1, **{i: 1 for i in range(begin, len(w))}})
    w.append(sum(w[begin:]))
    A = [[row.get(i, 0) * (1 if v > 0 else -1) for i, v in enumerate(w) if v]
         for row in rows]
    v = [abs(c) for c in w if c]
    assert len(v) <= 3*b and sum(v) <= 6*q and v[0] == 1 and v[-1] == q
    assert all(sum(c*t for c, t in zip(row, v)) == 0 for row in A)
    return v, A


def rank_mod_two(A):
    """A nonzero minor modulo two is also nonzero over the rationals."""
    pivots = {}
    for row in A:
        x = sum((c & 1) << i for i, c in enumerate(row))
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def first(k, t):
    d = 1
    while (-k) % d <= t:
        d += 1
    return d


def arithmetic():
    count = 0
    for p in (2, 3, 4, 5, 7, 20, 101, 10**5):
        for r in range(13):
            s, t = r+1, r//(p-1)
            M = 1 << (16*s*s).bit_length()
            for k in [*range(1, 1001), *[factorial(i)+delta for i in (10, 30, 100)
                                      for delta in range(-5, 6)]]:
                q = first(k, t)
                assert all(b % q for b in range(k, k+t+1))
                assert all(any(b%d == 0 for b in range(k, k+t+1)) for d in range(1,q))
                L = 8*M*q
                N = p*k+r
                if k < 4*L+r:
                    assert (k+r+1) + (p-1)*k - 1 == N
                else:
                    c, d = divmod(k, L)
                    a = p*c+p-1
                    assert 0 < d and (p-1)*(L-d) > r
                    assert a//p == c and c*L + max(0,N-a*L) < k
                    assert 3*M*a*q <= N and 6*s*a*q <= N
                count += 1
    print("Quota, residue and size checks", count)
    for k in range(1, 100001):
        even = k + k%2
        assert first(even, 0) <= first(k, 1) <= 2*first(even, 0)
    print("Odd versus even comparison, k = 1 through 100000")
    for r in range(41):
        R = r+2
        H = (r+1)**2
        # Divisibility only. This finite cutoff need not satisfy F(A) >= exp(J_0).
        A = 10*R*R
        L = lcm(*range(1, A+1))
        for u in (1, R*R+1):
            k = L+u
            assert first(k,r) == R
            if u == 1:
                assert all(k-1 == L and L % d == 0 for d in range(1, A+1))
            else:
                assert first(k-H,r+2*H) <= u+r+H+1
    print("Equal initial divisor and enlarged-interval separation, r = 0 through 40")


def pairings():
    for M in (2,4,8,16,32):
        seen = set()
        for d in range(1, M):
            pairs = [(i,i^d) for i in range(M) if i < (i^d)]
            assert len(pairs) == M//2 and not seen.intersection(pairs)
            seen.update(pairs)
        assert len(seen) == comb(M, 2)
    # Enumerate all 3^8 assignments for two types, M=4. The test really
    # evaluates all outcomes, including correlations between the two types.
    M = 4
    n = 0
    range_check = 0
    for v in product(range(3), repeat=2*M):
        unmatched = sum(M-max(Counter(v[j:j+M]).values()) for j in (0, M))
        largest = 0
        for d in range(1,M):
            pairs = [(offset+i, offset+(i^d)) for offset in (0,M)
                     for i in range(M) if i < i^d]
            vals = [sum(v[pair[(x&a).bit_count() % 2]]
                        for a,pair in enumerate(pairs, 1)) for x in range(8)]
            assert 4*(8*sum(z*z for z in vals)-sum(vals)**2) == 64*sum(
                (v[i]-v[j])**2 for i,j in pairs)
            largest = max(largest, max(vals)-min(vals))
        assert unmatched <= 2*largest**2
        range_check += largest <= 1
        n += 1
    print("Matching variance and total exceptions", n, "assignments of which",
          range_check, "have all widths at most one")


def convex():
    total = 0
    for P in range(1,11):
        for v in combinations_with_replacement(range(-2,3), P):
            K = sum(v)
            if K < 0 or K > P:
                continue
            # Coefficients of product_i (1 + y x^v_i), allowing negative v_i.
            c = {(0, 0): 1}
            for z in v:
                d = c.copy()
                for (b,t), a in c.items():
                    key = (b+1,t+z)
                    d[key] = d.get(key,0)+a
                c = d
            for b in range(1,P+1):
                outcomes = [(t,n) for (size,t),n in c.items() if size == b]
                assert sum(n for t,n in outcomes) == comb(P,b)
                base = [(i,comb(K,i)*comb(P-K,b-i)) for i in range(b+1)]
                for h in range(-1,b+2):
                    for sign in (-1,1):
                        def hinge(X):
                            return sum(n*max(0,sign*(t-h)) for t,n in X)
                        assert hinge(outcomes) >= hinge(base)
                        total += 1
    print("Exact convex inequalities for subset sums", total)


def exponents():
    count = 0
    for r in range(101):
        R, H = r+2, (r+1)**2
        T = 8 * (1 << (100*R**10-1).bit_length())
        prev = float('inf')
        for h in range(H+1):
            v = h+r+1
            lam = exp((v*log(v)-(h*log(h) if h else 0))/(v-h)-1)
            I = lambda x: lam-x + (x*log(x/lam) if x else 0)
            J = I(h)
            assert h < lam < v and v/e-1e-9 <= lam
            assert abs(I(v)-J)<1e-7 and J <= prev+1e-7
            assert floor(T*lam/(16*R**3)) >= 10*R**7
            assert 4*R**2*100*log(R,2) <= R**12.5
            prev = J
            count += 1
        assert prev <= 0.5000001
    print("Floating-point exponent and cutoff diagnostics", count)


if __name__ == "__main__":
    rng = Random(401)
    samples = [*range(2, 4097), *[rng.getrandbits(i)|2 for i in range(10, 257, 5)]]
    for q in samples:
        v,A = weights(q)
        assert rank_mod_two(A) == len(v)-1
    print("Signed systems, exact kernel and rank", len(samples))
    arithmetic()
    pairings()
    convex()
    exponents()
    print("PASS")

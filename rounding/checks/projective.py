"""Independent finite checks of the projective game construction and greedy bound.

Only prime fields are implemented here. Matrices use rows as tests and columns
as actions. Arithmetic is exact, including in the strict-threshold comparisons.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt
from random import Random


def require(test):
    if not test:
        raise AssertionError("finite check failed")


def N(j, q):
    return sum(q**i for i in range(j+1))


def dot(a, b):
    return sum(u*v for u, v in zip(a, b, strict=True))


def projective(k, q):
    """Incidence via vectors normalized at their first nonzero position."""
    require(q >= max(k, 2) and all(q % i for i in range(2, isqrt(q)+1)))
    vectors = [(0,)*j + (1,) + tail for j in range(k+1)
               for tail in product(range(q), repeat=k-j)]
    require(len(set(vectors)) == len(vectors) == N(k, q))
    return [tuple(int(dot(h, v) % q == 0) for v in vectors) for h in vectors]


def check_game(A, k, q):
    m, degree = N(k, q), N(k-1, q)
    t = Q(degree, m)
    require(len(A) == m and all(len(row) == m for row in A))
    # Uniform columns attain t against every row. Uniform rows force t
    # against every column, proving the unrestricted value by duality.
    require(all(sum(row) == degree for row in A))
    require(all(sum(col) == degree for col in zip(*A)))
    incident = [sum(bit << i for i, bit in enumerate(col)) for col in zip(*A)]
    checked = 0
    for size in range(1, k+1):
        for cols in combinations(range(m), size):
            common = (1 << m)-1
            for j in cols:
                common &= incident[j]
            require(common != 0)
            # A common row attains 1 for every weighting on this support.
            i = (common & -common).bit_length()-1
            require(all(A[i][j] == 1 for j in cols))
            checked += 1
    require(checked == sum(comb(m, j) for j in range(1, k+1)))
    # The upper rule may pick any one of these columns with repetition.
    _, error, _ = greedy(A, [Q(1, m)]*m, k, q)
    require(error == 1-t)
    print(f"PG({k},{q}): {m} rows and columns, value {t}, "
          f"{checked} supports forced to 1, exact loss {1-t}")


def greedy(A, x, k, q):
    """Verify the deterministic rule on a finite rational instance."""
    m, n = len(A), len(x)
    t = Q(N(k-1, q), N(k, q))
    require(1 <= k <= q and q >= 2 and m == N(k, q) and n >= 1)
    require(all(isinstance(v, (int, Q)) and v >= 0 for v in x) and sum(x) == 1)
    require(all(len(row) == n and all(isinstance(v, (int, Q)) and 0 <= v <= 1
                                       for v in row) for row in A))
    require(q*t < 1 and k*t < 1 and 2*t < 1)
    support = [i for i, a in enumerate(x) if a]
    means = [dot(row, x) for row in A]
    live = []
    for row, p in zip(A, means):
        if 1-p < t:
            row, p = [1-v for v in row], 1-p
        if p >= t:
            continue
        threshold = 1-k*(t-p)
        B = {i for i in support if row[i] > threshold}
        mass = sum(x[i] for i in B)
        require(0 < threshold <= 1 and mass <= p/threshold < t)
        live.append(B)
    require(len(live) <= m)
    trace = [len(live)]
    chosen = []
    for j in range(k, 0, -1):
        if j < k:
            require(len(live) <= N(j, q)-1 == q*N(j-1, q))
        counts = {i: sum(i in B for B in live) for i in support}
        average = sum(x[i]*counts[i] for i in support)
        require(average < N(j-1, q))
        i = min(support, key=counts.get)
        chosen.append(i)
        live = [B for B in live if i in B]
        require(len(live) == counts[i] <= average)
        trace.append(len(live))
    require(not live)
    error = max(abs(sum((row[i] for i in chosen), Q(0))/k-p)
                for row, p in zip(A, means))
    require(error <= 1-t)
    return tuple(chosen), error, tuple(trace)


def shifted_rows(A):
    """Remove a distinct incident entry per row via augmenting paths."""
    owner = {}

    def match(i, seen):
        for j, bit in enumerate(A[i]):
            if not bit or j in seen:
                continue
            seen.add(j)
            if j not in owner or match(owner[j], seen):
                owner[j] = i
                return True
        return False

    require(all(match(i, set()) for i in range(len(A))))
    require(len(owner) == len(A))
    rows = []
    for i, row in enumerate(A):
        v = [int(bit and owner[j] != i) for j, bit in enumerate(row)]
        rows.append(v if i % 2 else [1-a for a in v])
    return rows


def upper_examples():
    # Six adjacent pairs and one exact-mean triple. Alternating complement
    # rows exercise both tails. The seventh row is tight for the final mix.
    A = []
    for i in range(6):
        row = [Q(7, 8) if j in (i, i+1) else Q(1, 16) for j in range(7)]
        A.append(row if i % 2 else [1-v for v in row])
    A.append([1, 0, 1, 0, 1, 0, 0])
    x = [Q(1, 7)]*7
    choices, error, trace = greedy(A, x, 2, 2)
    require((choices, error, trace) == ((0, 2), Q(4, 7), (6, 1, 0)))
    print("Rational seven-row example: choices", choices, "survivors", trace,
          "error", error)

    # With uniform x the first entry equals the strict cutoff 3/7.
    # It must be excluded from B, whereas the second entry belongs to B.
    edge = [Q(3, 7), Q(4, 7), 0, 0, 0, 0, 0]
    choices, _, trace = greedy([edge]*7, x, 2, 2)
    require(choices == (0, 0) and trace == (7, 0, 0))

    A = shifted_rows(projective(3, 3))
    choices, error, trace = greedy(A, [Q(1, 40)]*40, 3, 3)
    require(trace[0:2] == (40, 12) and 0 < trace[2] < 4 and trace[3] == 0)
    print("Perturbed projective example: choices", choices, "survivors", trace,
          "error", error)

    rng = Random(127)
    total = 0
    for k, q in ((1, 2), (2, 2), (2, 3), (3, 3)):
        for trial in range(24):
            n = trial % 11 + 2
            weights = [rng.randrange(10) for _ in range(n)]
            weights[0] = 1
            if trial % 2 == 0:
                weights[-1] = 0
            x = [Q(a, sum(weights)) for a in weights]
            A = []
            for i in range(N(k, q)):
                row = [Q(rng.randrange(12), 11) if rng.randrange(3) == 0 else 0
                       for _ in range(n)]
                A.append(row if i % 2 else [1-a for a in row])
            greedy(A, x, k, q)
            total += 1
    print("Strict cutoff case and seeded rational examples", total)


if __name__ == "__main__":
    for k, q in ((1, 2), (2, 2), (2, 3), (3, 3)):
        check_game(projective(k, q), k, q)
    upper_examples()
    print("PASS (finite game and approximation checks)")

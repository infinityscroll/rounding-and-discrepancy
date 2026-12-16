"""Exact finite check of R_3 by type enumeration and integer color allocation.

Run with Python 3.10+ (standard library only). A tuple counts the types
ABC, AB, AC, BC, A, B, C in this order. Rows are labeled and may coincide.
The search does not use the decomposition into triangles and unit blocks.
"""

from functools import lru_cache
from itertools import product


def families(size):
    """List every type vector of constant row sum size exactly once."""
    for abc in range(size + 1):
        left = size - abc
        for ab in range(left + 1):
            for ac in range(left - ab + 1):
                for bc in range(left - max(ab, ac) + 1):
                    yield (abc, ab, ac, bc, left - ab - ac,
                           left - ab - bc, left - ac - bc)


def covers(k):
    """Generate a sufficient list of allocations for one color.

    Any cover contains an inclusion-minimal cover. Its triple count is
    at most k, its pair counts are at most k minus the triple count,
    and its singletons fill the exact deficits. Unused points can be
    assigned any color at the end.
    """
    for abc in range(k, -1, -1):
        left = k - abc
        # Given abc, each pair count can also be capped at k - abc.
        for ab, ac, bc in product(range(left + 1), repeat=3):
            # If both endpoints are overserved, one copy can be
            # dropped. Keep all inclusion-minimal covers.
            da, db, dc = left - ab - ac, left - ab - bc, left - ac - bc
            if ((ab and da < 0 and db < 0) or (ac and da < 0 and dc < 0)
                    or (bc and db < 0 and dc < 0)):
                continue
            yield (abc, ab, ac, bc, max(0, da), max(0, db), max(0, dc))


def make_test(k):
    choices = tuple(covers(k))

    @lru_cache(maxsize=65536)
    def feasible(p, x):
        abc, ab, ac, bc, a, b, c = x
        if abc + min(ab + ac + a, ab + bc + b, ac + bc + c) < p * k:
            return False
        if p == 1:
            return True
        for t, u, v, w, i, j, h in choices:
            if (t <= abc and u <= ab and v <= ac and w <= bc
                    and i <= a and j <= b and h <= c):
                rest = (abc - t, ab - u, ac - v, bc - w, a - i, b - j, c - h)
                if feasible(p - 1, rest):
                    return True
        return False

    return feasible


def main():
    print("All labeled equal-size type vectors, including coincident rows")
    print("Columns r=0,1,2,3 give obstructions/total. R is the first zero.")
    print(" p  k     r=0          r=1          r=2          r=3       R")
    total = tests = 0
    for k in range(1, 5):
        feasible = make_test(k)
        for p in range(2, 9):
            results = []
            for r in range(4):
                bad = count = 0
                for x in families(p * k + r):
                    count += 1
                    obstructed = not feasible(p, x)
                    bad += obstructed
                    odd_points = x[0] + x[4] + x[5] + x[6]
                    if obstructed != (k % 2 == 1 and odd_points + 3 * r < p):
                        raise AssertionError((p, k, r, x, obstructed))
                results.append((bad, count))
                total += count
                tests += 1
            found = next((r for r, (bad, _) in enumerate(results) if not bad), None)
            cells = " ".join(f"{bad:5}/{count:<6}" for bad, count in results)
            print(f"{p:2} {k:2} {cells}  {found}")
            expected = 0 if k % 2 == 0 else (p + 1) // 3
            if found != expected or any(bool(bad) != (r < expected)
                                        for r, (bad, _) in enumerate(results)):
                raise AssertionError((p, k, results, expected))
        feasible.cache_clear()
    print(f"PASS: {tests} parameter triples, {total} type vectors across tests.")
    print("Each obstruction test agreed with k odd and #odd-membership points + 3r < p.")
    print("In this range R_3(p,k) = 0 for even k and floor((p+1)/3) for odd k.")


if __name__ == "__main__":
    main()

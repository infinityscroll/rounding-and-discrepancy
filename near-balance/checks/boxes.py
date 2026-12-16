"""Bound the possible seven-coordinate obstructions by dyadic boxes."""
from functools import lru_cache
from itertools import combinations_with_replacement, product

choices = range(128)
all_bits = (1 << 128) - 1
# For each possible row R and half-integer target q+1/2, record
# both the coordinates used and the bitmask of the excluded roundings.
rows = []
for R in range(1,128):
    I = [i for i in range(7) if R >> i & 1]
    for q in range(len(I)):
        bad = sum(1 << t for t in choices if (t & R).bit_count() not in (q,q+1))
        rows.append((I,2*q+1,bad))

def cover(bad):
    options = [tuple(b for b in bad if b >> t & 1) for t in choices]
    order = sorted(choices,key=lambda t: len(options[t]))
    @lru_cache(None)
    def visit(left,budget):
        if not left:
            return True
        if not budget:
            return False
        first = next(t for t in order if left >> t & 1)
        return any(visit(left & ~b,budget-1) for b in options[first])
    return visit(all_bits,7)

def unresolved(L,D):
    # x_i in (L_i/D, (L_i+1)/D].
    possible = [(len(I),a,bad) for I,a,bad in rows
                if 0 < a*(D//2)-sum(L[i] for i in I) <= len(I)]
    if all(r == a for r,a,b in possible):         # Bx = B(1/2,...,1/2)
        return False
    if all(r == 4 and a == 3 for r,a,b in possible): # Bx = B(3/8,...,3/8)
        return False
    return cover([b for r,a,b in possible])

def ordered(L):
    return all(a >= b for a,b in zip(L,L[1:]))

boxes = [L[::-1] for L in combinations_with_replacement(range(8),7) if L[3]<4]
for D in (8,16,32,64):
    todo = [L for L in boxes if unresolved(L,D)]
    print(D,len(boxes),len(todo),flush=True)
    boxes = [child for L in todo
             for child in product(*[(2*a,2*a+1) for a in L]) if ordered(child)]
if todo:
    raise RuntimeError("unresolved boxes")

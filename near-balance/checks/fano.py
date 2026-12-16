"""Two seven-edge constructions. Run with a size to emit disjoint intervals."""
from itertools import combinations, product
from json import dumps
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")


def lines(complements):
    points = set(range(7))
    original = [{j, (j+1)%7, (j+3)%7} for j in range(7)]
    return [points-e for e in original] if complements else original


def family(n, complements):
    if complements:
        if n%8 != 5:
            raise ValueError("Complement construction requires size 5 mod 8")
        w = (n-1)//4
    else:
        if n%6 != 3:
            raise ValueError("Point construction requires size 3 mod 6")
        w = n//3
    edges = []
    for row in lines(complements):
        edge = [[i*w,(i+1)*w] for i in sorted(row)]
        if complements:
            edge.append([7*w,7*w+1])
        assert sum(b-a for a,b in edge)==n
        edges.append(edge)
    return {"edge_size": n, "vertex_count": 7*w + int(complements),
            "indexing": "zero-based half-open intervals",
            "edges": edges}


def main():
    residues = sorted(i for i in range(24) if i%6 == 3 or i%8 == 5)
    print("Residues modulo 24", residues)
    for c in (False,True):
        E = lines(c)
        for i in range(7):
            assert sum(i in e for e in E) == 3+c
        for i,j in combinations(range(7),2):
            assert sum(i in e and j in e for e in E) == 1+c
        total = 0
        minimum = 10**20
        for v in product([-3,-1,1,3], repeat=7):
            for z in ([-1,1] if c else [0]):
                signed = [sum(v[i] for i in e)+z for e in E]
                sq = sum(h*h for h in signed)
                formula = 2*sum(x*x for x in v)
                formula += 2*(sum(v)+2*z)**2-1 if c else sum(v)**2
                assert sq==formula and sq>=15 and max(map(abs,signed))>=3
                minimum = min(sq, minimum)
                total += 1
        for w in [1,3,5,25,101,10**40+1]:
            assert len(family((3+c)*w+c,c)["edges"]) == 7
        print("Complement" if c else "Lines", total, "sign assignments, min squared norm", minimum)
    print("PASS")

if __name__ == "__main__":
    if len(sys.argv)==1:
        main()
    else:
        n = int(sys.argv[1])
        if n<=0 or (n%6!=3 and n%8!=5):
            raise SystemExit("Enter a positive integer 3 mod 6 or 5 mod 8")
        print(dumps(family(n,n%6!=3), indent=2))

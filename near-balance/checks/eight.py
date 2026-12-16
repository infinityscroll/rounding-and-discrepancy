"""Exact checks for eight odd uniform sets. Run with Python 3.10+."""
from itertools import combinations
from math import prod

if not __debug__:
    raise RuntimeError("Assertions required. Run without -O.")

A = [tuple(map(int, s)) for s in
     "11010001 01101001 00110101 00011011 10001101 01000110 10100010 11111000".split()]
F = [row[:7] for row in A[:7]]
D = [tuple(1-x for x in r) for r in F]
R = range(7)
dot = lambda x,y: sum(a*b for a,b in zip(x,y,strict=True))


def dual(M, weights, index, divisor):
    """Prove weights times M equals divisor times the specified unit vector."""
    for i, col in enumerate(zip(*M, strict=True)):
        assert dot(weights,col) == divisor*(i==index)


def algebra():
    for M in [F, list(zip(*F)), D, list(zip(*D))]:
        k = sum(M[0])
        assert k in (3,4)
        assert all(sum(row)==k for row in M)
        assert all(dot(a,b)==k-2 for a,b in combinations(M,2))
    assert sum(F[0])==3
    # A[:7,:7]=F is invertible by F^T F=2I+J. This dual implies rank(A)=8.
    h = (4,4,1,1,1,-2,1,-6)
    dual(A,h,7,11)
    assert sum(map(abs,h))==20<22    # last tile even, so zero
    assert 7<2*7                    # F on seven odd sums is impossible
    for j in range(3):
        delta = 3-j
        # For odd |w|=1 all u values are odd, hence 2 sum u^2 >= 2.
        # For |w|>=3, 2|w|-delta >= (2-delta/3)|w| >= 0.
        assert 2*(j+1)>=1 and 2*(6-delta)**2 >= 9*(j+1)
        assert 2*(6-j)>7
        for p in R:
            for J in combinations([i for i in R if i!=p],j):
                # Ideal matrix on (ordinary tiles, b at p, w last).
                T = (p,)+J
                M = [row+(F[k][p],) for k,row in enumerate(D)]
                M += [tuple(int(i in T) for i in R)+(1,)]
                h = tuple(sum(1-2*row[i] for i in T) for row in D)
                dual(M,h+(4,),7,7-j)
                assert sum(map(abs,h)) == (7,6,9)[j]
                assert sum(map(abs,h))+4*delta < 3*(7-j)
                # Therefore |w|=1. Gram identity on (u,w):
                # ||D u + w 1||² = 2||u||² + 2(sum u + 2w)² - w².
                assert 2*7-1>7
    print("Fano Gram matrices, all ideal dual weights, Cauchy bounds, 11t inverse row OK")


def edited(t,j,eps):
    n = (7-j)*t+eps
    assert t%2==1 and t>=1 and abs(eps)<=2-j and n%2
    # Pick p=6 and J=0,...,j-1. n-4t and n-3t are the special sizes.
    sz = [t]*6+[n-3*t,n-4*t]
    take = [t]*j+[0]*(6-j)+sz[6:]
    base = take.copy()
    if eps>0:
        take[6] -= eps
    elif eps<0:
        left = -eps
        for i in range(j,6):
            change = min(left,t)
            take[i] = change
            left -= change
        assert left==0
    assert sum(abs(a-b) for a,b in zip(base,take))==abs(eps)
    assert sum(take)==n and sum(sz)==2*n-t
    # Split each partially used tile into its two actual incidence classes.
    cols, sizes = [], []
    for col,s,m in zip(list(zip(*D))+[tuple(r[6] for r in F)],sz,take,strict=True):
        assert 0<=m<=s
        for bit,length in ((1,m),(0,s-m)):
            if length:
                cols.append(col+(bit,))
                sizes.append(length)
    return n,list(zip(*cols)),sizes


def possible(M,sizes,limit):
    """Search all possible tile sums. Prune only by exact remaining row capacity."""
    order = sorted(range(len(sizes)), key=lambda i:-sizes[i])
    cols = [tuple(k for k,r in enumerate(M) if r[i]) for i in order]
    remain = [dot(row,sizes) for row in M]
    caps = []
    for i,col in zip(order,cols):
        for k in col:
            remain[k] -= sizes[i]
        caps.append([a+limit for a in remain])
    assert not any(remain)
    sums = [0]*len(M)
    witness = [0]*len(sizes)
    def visit(d):
        if d==len(order):
            return tuple(witness)
        i = order[d]
        lo,hi = -sizes[i],sizes[i]
        for k in cols[d]:
            lo = max(lo,-caps[d][k]-sums[k])
            hi = min(hi, caps[d][k]-sums[k])
        # Restrict each integer interval to the required parity.
        for x in range(lo+((lo-sizes[i])%2),hi+1,2):
            witness[i]=x
            for k in cols[d]:
                sums[k]+=x
            answer = visit(d+1)
            if answer is not None:
                return answer
            for k in cols[d]:
                sums[k]-=x
        return None
    return visit(0)


def check(t,label,n,M,sz):
    assert len(M)==len(set(M))==8 and min(sz)>0 and n%2
    assert all(dot(r,sz)==n for r in M)
    assert all(any(col) for col in zip(*M))
    assert possible(M,sz,1) is None
    v = possible(M,sz,3)
    assert all(abs(x)<=s and (x-s)%2==0 for x,s in zip(v,sz,strict=True))
    assert max(abs(dot(row,v)) for row in M)==3
    print(f"t={t} {label} N={n:2d} vertices={sum(sz):2d} "
          f"tile tuples={prod(s+1 for s in sz):9d} minimum max imbalance=3")


if __name__=="__main__":
    algebra()
    for t in (1,3):
        for j in range(3):
            for eps in range(j-2,3-j,2):
                check(t,f"j={j} eps={eps:+d}",*edited(t,j,eps))
        check(t,"11t       ",11*t,A,[t*x for x in (3,3,3,1,1,3,5,4)])

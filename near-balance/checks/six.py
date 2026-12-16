"""Exact search for obstructions to rounding a half-integral image, at most six rows."""
from itertools import combinations_with_replacement
from functools import lru_cache
from math import gcd

if not __debug__:
    raise RuntimeError("Enable assertions.")


def covers(masks, size, j):
    allbits=(1<<size)-1
    choices=[[a for a in masks if a>>i&1] for i in range(size)]
    @lru_cache(None)
    def f(left,j):
        if not left:
            return ()
        if not j or j * max((a&left).bit_count() for a in masks) < left.bit_count():
            return None
        p=min((choices[i] for i in range(size) if left>>i&1),key=len)
        for a in p:
            answer=f(left&~a,j-1)
            if answer is not None:
                return (a,)+answer
        return None
    if not masks:
        return None
    return f(allbits,j)


def test(s, bound, j):
    assignments=range(1<<s)
    sets=[[i for i in range(s) if S>>i&1] for S in assignments]
    sums=[[(S&x).bit_count() for x in assignments] for S in assignments]
    trials = queries = 0
    for d in range(1,bound+1):
        for vec in combinations_with_replacement(range(1,2*d),s):
            if vec[0]+vec[-1]>2*d or gcd(d,*vec)>1:
                continue
            trials+=1
            fail={}
            for S,inds in enumerate(sets):
                z=sum(vec[i] for i in inds)
                if z%(2*d)!=d:
                    continue
                m=z//(2*d)
                mask=sum(1<<x for x in assignments if sums[S][x] not in (m,m+1))
                if mask:
                    fail[mask]=S
            if not fail or any(not any(a>>x&1 for a in fail) for x in assignments):
                continue
            queries+=1
            out=covers(fail,1<<s,j)
            if out is not None:
                print('FAILED',s,d,vec,[sets[fail[a]] for a in out])
                return False
    print('s =',s,'tested vectors',trials,'full mask unions',queries,'no cover of size',j)
    return True


if __name__=='__main__':
    for s,bound in enumerate([0,1,1,2,3,6,14]):
        if s>0 and not test(s,bound,6):
            raise RuntimeError("Fractional counterexample")

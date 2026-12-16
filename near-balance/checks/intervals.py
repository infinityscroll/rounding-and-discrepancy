"""Finite comparisons of the one-integer and interval formulas."""
from math import log, exp
def first(k,t):
    # Every interval of length t+1 meets each modulus from 1 through t+1.
    d=t+2
    while (k+t)//d > (k-1)//d:
        d+=1
    return d

def F(q):
    assert q >= 2
    return 1+log(q)/log(log(3*q))

def rate(h,r):
    if h < 0:
        return float("inf")
    x = h+r+1
    lam = exp((x*log(x) - (h*log(h) if h else 0))/(r+1)-1)
    return lam-h + (h*log(h/lam) if h else 0)

def params(k,r,H):
    d = r+2*H+1
    b = k-H+(-(k-H))%d
    a = max(0,k-b,b-k-r)
    s = first(b,0)
    assert k-H <= b <= k+r+H and b%d==0 and a<=H
    arr = [first(k-h,r+2*h) for h in range(H+1)]
    assert all(q <= d for q in arr[:a])
    assert all(s <= q <= d*s for q in arr[a:])
    return d,a,s,arr

def main():
    intervals = vertices = profiles = 0
    for k in [*range(1,151), *[1000+z for z in range(-5,6)]]:
        for r in range(10):
            N = 2*k+r
            for u in sorted(set([r+1,r+2,N//3+r+1,N,2*N+5])):
                B = (N+u-1)//u
                H = min(B,k//8)
                d,a,s,arr = params(k,r,H)
                A = lambda h: B**(r+1)/(1+h)**r
                raw = min(max(F(q),A(h)) for h,q in enumerate(arr))
                cap = A(a-1) if a else float("inf")
                lo = max(A(H), min(F(s),cap))
                hi = max(lo,F(d)+F(s) if a==0 or cap >= F(s) else F(d)) if d>=2 else lo
                assert lo <= raw+1e-9 and raw <= hi+1e-9
                intervals += len(arr)
                vertices += 1
            H = min(k-1,(r+1)**2)
            d,a,s,arr = params(k,r,H)
            raw = min(max(log(F(q)),rate(h,r)) for h,q in enumerate(arr))
            lo = max(rate(H,r), min(log(F(s)),rate(a-1,r)))
            hi = lo + (log(1+F(d)) if d>=2 else 0)
            assert lo <= raw+1e-9 and raw <= hi+1e-9
            intervals += len(arr)
            profiles += 1
    print("Interval moduli checked", intervals)
    print("Vertex and tolerance comparisons", vertices, profiles)
    print("PASS")

if __name__ == "__main__":
    main()

"""Local checks of identities in Sections 1-4. No third-party packages."""
from fractions import Fraction as F
from math import comb, log, exp, sqrt, isclose, prod
from itertools import combinations, product, combinations_with_replacement

def require(q):
    if not q:
        raise ValueError("check failed")

def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))

def root(k, u):
    def rate(z):
        return z-k-k*log(z/k)
    lo, hi = float(k), float(k+u+sqrt(u*(u+2*k))+1)
    for _ in range(90):
        mid = (lo+hi)/2
        if rate(mid) < u:
            lo = mid
        else:
            hi = mid
    require(isclose(rate(hi),u,rel_tol=1e-7,abs_tol=1e-8))
    return hi

def rates():
    a = root(1,1)
    print("Fixed ratio H/k=1. Upper root %.9f. CHS lower expression %.9f." %
          (a,1/(1-exp(-1))))
    count = 0
    for h in (60,90,200,1000,10000):
        for k in [1,2,3,10,100,1000,10000,100000,1000000,10**8,10**10]:
            y = root(k,h)-k
            require(y*y/(2*(k+y)) <= h+1e-6 and y*y/(2*k) >= h-1e-6)
            for u in (h-10*log(h), h+2*log(h)+80):
                ratio = (root(k,u)-k)/y
                require(min(1,u/h)-1e-7 <= ratio <= max(1,u/h)+1e-7)
                count += 1
    print("Floating point diagnostics of inverse rate and concavity",count)

def hessian():
    # The left side is a sum of directional second derivatives taken
    # directly in product form. The right side uses the projection identity.
    n = 4
    ncheck = 0
    for c in ((1,1,1,1),(0,1,2,3),(3,0,0,1),(1,0,1,0)):
        for w in product((0,1), repeat=n):
            perp = [F(i)-F(dot(c,w)*j,dot(c,c)) for i,j in zip(w,c)]
            normals = [c]+([perp] if any(perp) else [])
            Q = [[sum(F(v[i]*v[j],dot(v,v)) for v in normals)
                   for j in range(n)] for i in range(n)]
            P = [[int(i==j)-Q[i][j] for j in range(n)] for i in range(n)]
            require(all(dot(P[i],P[j])==P[i][j] for i,j in product(range(n), repeat=2)))
            for q in product((F(0),F(1,4),F(1,2)),repeat=n):
                y = [F(v,7) for v in (1,2,3,4)]
                z = [1-x*r for x,r in zip(y,q)]
                a = [r/v for r,v in zip(q,z)]
                # P^2=P, so the sum over P e_l gives the projected trace.
                trace = 2*sum(q[i]*q[j]*prod(z[k] for k in range(n) if k not in (i,j))
                            *dot(P[i],P[j]) for i,j in combinations(range(n),2))
                expected = prod(z)*(sum(Q[j][j]*a[j]**2 for j in range(n))
                                    -sum(dot(row,a)**2 for row in Q))
                beta = max(q)/(1-max(q))
                require(trace == expected and trace <= prod(z)*len(normals)*beta**2)
                ncheck += 1
    print("Exact projected Hessian identities and inequalities",ncheck)

def tails():
    # Independently generate every multiset by its ordered partition of T.
    count = 0
    for k in (1,2,3,4):
        for r in (2,3):
            T = r*max(1,k-1)
            m = T+3
            for u in combinations_with_replacement(range(T+1),T):
                if sum(u) != T:
                    continue
                for s in range(k):
                    bad = sum(sum(u[i] for i in chosen)<k
                              for chosen in combinations(range(T),s))
                    require(r*bad >= comb(T,s))
                    count += 1
            for d in range(1,m):
                p = F(d,m)
                def pmf(n,z):
                    return (comb(n,z)*p**z*(1-p)**(n-z)
                            if 0<=z<=n else F(0))
                for s in range(T+1):
                    hyp = (F(comb(T,s)*comb(m-T,d-s),comb(m,d))
                           if 0 <= d-s <= m-T else F(0))
                    require(hyp == pmf(T,s)*pmf(m-T,d-s)/pmf(m,d))
                    count += 1
    print("Exact equipartition and hypergeometric identities or bounds",count)

def designs():
    ncheck = 0
    for n in (4,8,16,32):
        rows = [tuple((-1)**((i&j).bit_count()) for j in range(n)) for i in range(n)]
        for i,j in product(range(n),repeat=2):
            require(dot(rows[i],rows[j])==n*(i==j))
        for k in range(1,101):
            a = max(0,(4*k-n+2*n-1)//(2*n))
            b = n*(2*a+1)//4
            require(k<=b<k+n/2)
            require(all(sum(1 for z in row if z>0)*(2*a+1)==2*b for row in rows[1:]))
            ncheck += 1
    print("Sylvester orthogonality and demand choices",ncheck)

if __name__=="__main__":
    rates()
    hessian()
    tails()
    designs()
    print("PASS")

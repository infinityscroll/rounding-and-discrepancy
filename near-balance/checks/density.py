"""Residues certified by Theorems 9.1 and 10.1. Unknown means unclassified."""
from collections import Counter
from math import lcm, gcd
from fractions import Fraction
import sys


def classify(n):
    if n < 3 or n % 2 == 0:
        raise ValueError("Size must be odd and at least 3")
    sizes = []
    if n % 6 == 3:
        sizes.append(7*n//3)
    if n % 8 == 5:
        sizes.extend(((7*n-3)//4,(7*n+1)//4))
    if sizes:
        return 7, sorted(sizes)
    for d, e in [(7,0),(7,-2),(7,2),(6,1),(6,-1),(5,0),(11,0)]:
        t, r = divmod(n-e,d)
        if r==0 and t>0 and t%2==1:
            return 8,(d,t,e)
    return "at least 8",None


if len(sys.argv)>1:
    n = int(sys.argv[1])
    answer, witness = classify(n)
    print("Minimum number of sets:",answer)
    if answer == 7:
        print("All possible union sizes:",witness)
    elif answer == 8:
        print("Construction N = d*t + e. The tuple (d,t,e) is",witness)
    else:
        print("No matching upper bound here.")
else:
    period = lcm(6,8,10,12,14,22)
    counts = Counter()
    for n in range(3,period+3,2):
        a,b=classify(n)
        if classify(n+period)[0]!=a:
            raise RuntimeError(n)
        counts[a]+=1
    if counts!=Counter({7:2310,8:1830,"at least 8":480}):
        raise RuntimeError(counts)
    print("Odd classes modulo",period)
    for key,value in counts.items():
        print(key,value, Fraction(value,period//2))
    print("Exact fraction covered",Fraction(counts[7]+counts[8],period//2))
    print("First unresolved examples",[n for n in range(3,200,2) if classify(n)[1] is None][:7])

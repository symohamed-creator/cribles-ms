from nt import *
from math import gcd, log, isqrt
W=210
cols=[a for a in range(W) if gcd(a,W)==1]
sq={}
for a in cols: sq[a*a%W]=sq.get(a*a%W,0)+1
def c(a): 
    r=1
    for p in (3,5,7): r*=1+L(a,p)
    return r
print(sorted(sq.items()), all(sq.get(a,0)==c(a) for a in cols))
# energy local
def E(W):
    cols=[a for a in range(W) if gcd(a,W)==1]
    R={}
    for a in cols:
        for b in cols: R[(a+b)%W]=R.get((a+b)%W,0)+1
    return sum(v*v for v in R.values())
for W,ps in ((30,(3,5)),(210,(3,5,7))):
    pr=1
    for p in ps: pr*=(p-1)**2+(p-1)*(p-2)**2
    print("E",W,E(W),pr)
# A4 forms h=1
for q in (3,7,11,19,43,67,163):
    k=(q+1)//4
    rep=set()
    B=10**5
    for y in range(0,isqrt(4*B//q)+2):
        for x in range(-isqrt(4*B)-2, isqrt(4*B)+3):
            v=x*x+x*y+k*y*y
            if 0<v<B: rep.add(v)
    bad=[p for p in primerange(2,B) if p!=q and ((p in rep)!=(L(p,q)==1))]
    print("q",q,"bad",bad[:5])
# x^2+3y^2 vs x^2+xy+y^2 for primes
rep3=set(x*x+3*y*y for x in range(0,320) for y in range(0,190))
print("x2+3y2", [p for p in primerange(5,10**5) if (p in rep3)!=(p%3==1)][:5])

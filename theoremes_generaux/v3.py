from nt import *
from math import log
X=1990000
ps=primerange(3,X)
c={h:sum(1 for p in ps if isprime(p+h)) for h in (2,4,6,10,30,210)}
def S(h):
    r=1
    for p in factorint(h):
        if p>2: r*=(p-1)/(p-2)
    return r
for h in c: print(h,c[h],round(c[h]/c[2],3),round(S(h),3))

from nt import *
from math import log, gcd
def S(N):
    r=1.3203236
    for p in factorint(N):
        if p>2: r*=(p-1)/(p-2)
    return r
def r(N): return sum(1 for p in range(3,N-2,2) if sv[p] and sv[N-p])
def I(N,steps=20000):
    import math
    a,b=2.0,N-2.0;h=(b-a)/steps;s=0
    for i in range(steps):
        t=a+(i+.5)*h;s+=1/(math.log(t)*math.log(N-t))
    return s*h
for N in (100,1000,10000,100000,1000000,1000002,1000020,1000110):
    rr=r(N);s=S(N)
    print(N,rr,round(rr/(s*N/log(N)**2),3),round(rr/(s*I(N)),3), round(rr/(s*N/(log(N)-1)**2),3))

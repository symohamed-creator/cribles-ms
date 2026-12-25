import numpy as np, math
from math import gcd
def units(W): return [a for a in range(W) if gcd(a,W)==1]
def primesW(W):
    ps=[];n=W
    for p in range(2,W+1):
        if n%p==0: ps.append(p); n//=p
    return ps
print("== A. paires de colonnes")
for W in [6,30,210,2310]:
    G=units(W); R=np.zeros(W,int)
    for a in G:
        for b in G: R[(a+b)%W]+=1
    ok=all(R[N]==np.prod([ (1 if p==2 and N%2==0 else 0) if p==2 else ((p-1) if N%p==0 else (p-2)) for p in primesW(W)]) for N in range(W))
    even=[N for N in range(0,W,2)]
    E=int((R**2).sum()); n=len(G)
    print(W,'phi',n,'|G+G|',int((R>0).sum()),'= W/2',W//2,'formule ok',ok,'energie',E,'E/n^3',round(E/n**3,3))
    if W==30: print('  R30:',{N:int(R[N]) for N in range(0,30,2)})
print("== B. carres")
for W in [30,210]:
    G=units(W); print(W,'carres',sorted(set(a*a%W for a in G)))

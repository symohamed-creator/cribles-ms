# Racines primitives 2, 3, 5 jusqu'a 10^7 : parts, et premiers ou aucune des trois n'est racine primitive
import numpy as np
N=10**7
spf=np.zeros(N+1,dtype=np.int32)
for i in range(2,N+1):
    if spf[i]==0:
        spf[i::i][spf[i::i]==0]=i
pr=[p for p in range(7,N+1) if spf[p]==p]
def factors(n):
    f=set()
    while n>1:
        p=int(spf[n]); f.add(p)
        while n%p==0: n//=p
    return f
c={2:0,3:0,5:0}; any_=0; none=0
for p in pr:
    fs=factors(p-1); ok={}
    for a in (2,3,5):
        ok[a]=all(pow(a,(p-1)//q,p)!=1 for q in fs)
        c[a]+=ok[a]
    if any(ok.values()): any_+=1
n=len(pr)
print('premiers',n, {a:round(c[a]/n,4) for a in c}, 'au moins un', round(any_/n,4), 'Artin 0.3740')

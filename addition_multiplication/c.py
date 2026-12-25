import numpy as np, math
from math import gcd, isqrt
M=10_000_000
s=np.ones(M+1,bool); s[:2]=False
for i in range(2,isqrt(M)+1):
    if s[i]: s[i*i::i]=False
n=np.arange(M+1)
G=[1,7,11,13,17,19,23,29]
liv=(np.gcd(n,30)==1)&(n>1)
fa=liv&~s
print('== C1 MS-30 jusqu a 1e7 : premiers, faux amis, carres de premiers par colonne')
sq=np.zeros(M+1,bool)
for p in range(7,isqrt(M)+1):
    if s[p]: sq[p*p]=True
for a in G:
    c=(n%30==a)
    print(a, int((s&c).sum()), int((fa&c).sum()), int((sq&c).sum()))
# semiprimes p*q in col / squares
print('== C2 x^2+3y^2 et les rayons')
L=200000
rep=np.zeros(L+1,bool)
for x in range(isqrt(L)+1):
    for y in range(isqrt((L-x*x)//3)+1):
        rep[x*x+3*y*y]=True
pr=[p for p in range(5,L+1) if s[p]]
print('premiers 6k+1 non representes:',sum(1 for p in pr if p%6==1 and not rep[p]),' premiers 6k-1 representes:',sum(1 for p in pr if p%6==5 and rep[p]))
# semiprimes >3 factors: rule
bad=0;cnt={'++':[0,0],'--':[0,0],'-- carre':[0,0],'+-':[0,0]}
small=[p for p in pr if p<isqrt(L)+1000]
for i,p in enumerate(pr):
    if p*p>L: break
    for q in pr[i:]:
        m=p*q
        if m>L: break
        if p==q and p%6==5: k='-- carre'
        elif p%6==1 and q%6==1: k='++'
        elif p%6==5 and q%6==5: k='--'
        else: k='+-'
        cnt[k][0]+=1; cnt[k][1]+=int(rep[m])
print('semi-premiers pq <=',L,'(total, representes x^2+3y^2):',cnt)
# count of reps up to L: Landau-Ramanujan type
for X in [10**3,10**4,10**5,2*10**5]:
    k=int(rep[1:X+1].sum()); print(X,k, round(k*math.sqrt(math.log(X))/X,4))

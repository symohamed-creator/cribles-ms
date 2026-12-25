# Contre-exemples à trois facteurs n = p·q·s (p < q < s premiers) de la roue 5, avec n ≡ ±2 (mod 5).
# Descente de Frobenius : s divise le contenu G(pq) de (x − 1)^(pq) − x^(pq) + 1 modulo x^5 − 1, calculé sur Z,
# quelle que soit la taille de s ; puis on teste les côtés p et q.   usage : python3 trois.py borne_pq tranche nb_tranches
import sys, time
from math import gcd
exec(open('deux2.py').read().split('GROS=[]')[0])
GROS=[]
B=int(sys.argv[1]); k=int(sys.argv[2]); K=int(sys.argv[3]); r=5
P=[p for p in premiers(B//7+1) if p>5]
paires=[(p,q) for i,p in enumerate(P) for q in P[i+1:] if p*q<=B]
t0=time.time(); cand=0; triv=0; vrais=[]; gmax=0; npaires=0
for idx,(p,q) in enumerate(paires):
    if idx%K!=k: continue
    npaires+=1
    g=contenu(p*q,r); gmax=max(gmax,abs(g))
    for s in set(fact(abs(g))) if g else []:
        if s<=q: continue
        cand+=1; n=p*q*s
        if (n*n)%r==1 or n%r==0: triv+=1; continue
        if cote(q*s,n,r,p) and cote(p*s,n,r,q): vrais.append((p,q,s))
print(f"tranche {k}/{K} : {npaires} paires p < q, pq ≤ {B} ; premiers s > q divisant le contenu : {cand}, dont {triv} exclus (n² ≡ 1 ou 5 | n) ; contre-exemples : {vrais} ; plus grand contenu : {gmax} ; non certifiés : {len(GROS)} ({time.time()-t0:.0f} s)",flush=True)

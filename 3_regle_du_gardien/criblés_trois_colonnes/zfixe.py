# z fixé : le troisième cumulant des criblés est périodique en M (période P/30), donc K_z(M) = O(1/M).
# Calcul exact sur une période (origines alignées t ≡ 0 mod 30), z = 13, P = 30030, triplet de colonnes (1, 7, 13).
import numpy as np
P=30030; z=13
s=np.ones(P,dtype=np.int64)
for p in (2,3,5,7,11,13): s[::p]=0
s[1]=1  # 1 n'a pas de facteur <= z
W=np.prod([1-1/p for p in (7,11,13)])
def K(M):
    H=30*M; mu=W*M; V=8/30*W
    ss=np.concatenate([s]*(H//P+2))
    cs=np.concatenate([[0],np.cumsum(ss)])
    tot=0.0
    # comptes par colonne : n ≡ r (mod 30) dans [t, t+H), t multiple de 30
    cols=[1,7,13]
    acc=[]
    for r in cols:
        c=ss[r::30]; cc=np.concatenate([[0],np.cumsum(c)])
        k0=np.arange(P//30); acc.append(cc[k0+M]-cc[k0]-mu)
    d=acc[0]*acc[1]*acc[2]
    return d.mean()/(mu*V*V), (d.mean())
for M in [10,30,100,300,1001,2002,3003,10010]:
    k,t=K(M); print(M,'K_z(M)=%.5f'%k,'T_z(M)=%.5f'%t)

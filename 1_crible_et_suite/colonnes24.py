# LISEZMOI : colonnes mod 24 des familles, et dispersion des carres (parties 2, 4, 5).
import numpy as np
from collections import Counter
M=2_000_000
s=np.ones(M+1,bool); s[:2]=False
for i in range(2,int(M**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.flatnonzero(s)
print("=== Colonnes mod 24 ===")
print("carres de premiers >=5      :",sorted(set((int(p)**2)%24 for p in P[2:5000])))
print("Mersenne 2^p-1 (p impair)   :",sorted(set((2**int(p)-1)%24 for p in P[1:30])))
print("parfaits p>=5               :",sorted(set((2**(int(p)-1)*(2**int(p)-1))%24 for p in P[2:30])))
print("Fermat F_k, k>=2 : mod 24   :",sorted(set((2**(2**k)+1)%24 for k in range(2,14))),
      " mod 120 :",sorted(set((2**(2**k)+1)%120 for k in range(2,14))))
isp=s
p=P[(P>=5)&(2*P+1<=M)]; sgp=p[isp[2*p+1]]; sgq=2*sgp+1
print(f"\nSophie Germain : {len(sgp)} paires sous {M}")
print("  p mod 24 :",dict(sorted(Counter((sgp%24).tolist()).items())))
print("  q mod 24 :",dict(sorted(Counter((sgq%24).tolist()).items())))
print("  p mod 12 :",dict(sorted(Counter((sgp%12).tolist()).items())))
jum=P[(P>=5)&(P+2<=M)]; jum=jum[isp[jum+2]]
cou=P[(P>=5)&(P+4<=M)]; cou=cou[isp[cou+4]]
print("  jumeaux p mod 24 :",dict(sorted(Counter((jum%24).tolist()).items())))
print("  cousins p mod 24 :",dict(sorted(Counter((cou%24).tolist()).items())))
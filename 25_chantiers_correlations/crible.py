# 2. La loi pour les criblés : identité exacte (théorème chinois) et sa plage
import numpy as np, math
M=10**7
def primes(n):
    s=np.ones(n+1,bool); s[:2]=False
    for p in range(2,int(n**.5)+1):
        if s[p]: s[p*p::p]=False
    return np.nonzero(s)[0]
P=primes(10**5)
g=0.5772156649+math.log(2*math.pi)
Hs=[10**2,10**3,10**4,10**5,10**6,10**7]
print("z     V(z)     H: λ exact | λ loi (δ=V) | écart/V")
for z in (10**3,10**4,10**5):
    a=np.ones(M+1); a[0]=0
    V=1.0; C=1.0
    for p in P[P<=z]:
        V*=1-1/p
        if p==2: C*=0.0; continue
    # 𝔖_z(h) = Π_{p≤z} f_p(h)
    S=np.ones(M+1)
    for p in P[P<=z]:
        if p==2:
            S[1::2]=0; S[0::2]*=2
        else:
            S*=1-1/(p-1)**2
            S[0::p]*=(p/(p-1))/(1-1/(p-1)**2)
    a=S-1; a[0]=0
    A1=np.cumsum(a); A2=np.cumsum(np.arange(M+1)*a)
    row=[]
    for H in Hs:
        T=H*A1[H-1]-A2[H-1]   # Σ_{1≤h<H}(H−h)a(h)
        lam=1+V*((2*T)/H-1)
        law=1-V*math.log(2*math.pi*math.exp(0.5772156649)*H/math.e)
        row.append(f"{H:.0e}: {lam:.4f} | {law:.4f} | {(lam-law)/V:+.3f}")
    print(z, f"{V:.5f}", " ; ".join(row))

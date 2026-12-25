# 1. Lemme de Kuperberg pondéré : Σ_{h≡c (N), h≠0} r_w(h)(S_N(h) − 1) = − r_w(0) (φ(N)/N) Λ(m)/φ(m) + petit
import numpy as np, math
def primes(M):
    s=np.ones(M+1,bool); s[:2]=False
    for p in range(2,int(M**.5)+1):
        if s[p]: s[p*p::p]=False
    return np.nonzero(s)[0]
N=30; Np=[2,3,5]
P=primes(2000000)
CN=1.0
for p in P:
    if p in Np: continue
    CN*=1-1/(p-1)**2
def SN(H):
    f=np.ones(H+1)
    for p in P:
        if p>H: break
        if p in Np: continue
        f[p::p]*=(p-1)/(p-2)
    return CN*f
phiN=8
def Lam(m):
    for p in Np:
        k=m
        while k%p==0: k//=p
        if k==1: return math.log(p)
    return 0.0
def phi(m):
    r=m
    for p in Np:
        if m%p==0: r=r//p*(p-1)
    return r
for H in (30000,300000):
    S=SN(H); u=(np.arange(H)+0.5)/H
    for name,w in (('net',np.ones(H)),('triangle',1-np.abs(2*u-1)),('cos2',np.sin(np.pi*u)**2)):
        r=np.correlate(w,w,'full')[H-1:]
        out=[]
        for c in (10,6,2,12):
            m=N//math.gcd(c,N)
            hs=np.arange(1,H)
            mask_p=(hs% N)==c; mask_m=((-hs)%N)==c
            val=np.sum(r[1:H][mask_p]*(S[1:H][mask_p]-1))+np.sum(r[1:H][mask_m]*(S[1:H][mask_m]-1))
            pred=-r[0]*(phiN/N)*Lam(m)/phi(m)
            out.append(f"c={c} m={m}: {val/r[0]:+.6f} prévu {pred/r[0]:+.6f}")
        print(H,name," | ".join(out))

import numpy as np, math
M=10**7
s=np.ones(M+1,bool); s[:2]=False
for p in range(2,int(M**.5)+1):
    if s[p]: s[p*p::p]=False
P=np.nonzero(s)[0]
res={1000:[0.5165,0.3368,0.2031,0.1151,0.0608,0.0306],10000:[0.6358,0.4942,0.3592,0.2500,0.1690,0.1096],100000:[0.7083,0.5945,0.4825,0.3736,0.2819,0.2090]}
Hs=[10**2,10**3,10**4,10**5,10**6,10**7]
for z,lams in res.items():
    V=float(np.prod(1-1/P[P<=z].astype(float)))
    # w(q) = μ²(q)/φ(q) si q z-friable, 0 sinon : produit sur p de facteurs
    w=np.ones(M+1)
    for p in P:
        if p<=z:
            w[p::p]/=(p-1)
            if p*p<=M: w[p*p::p*p]=0
        else:
            w[p::p]=0
    w[0]=0
    G=np.cumsum(w)
    print(z, "G(100)=%.4f"%G[100], " ".join(f"{H:.0e}: κ={(1-l)/V-G[H]:+.3f}" for H,l in zip(Hs,lams)))

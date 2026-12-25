# Covariance exacte des survivants d'un crible arrete a z, moyennee sur toutes les origines modulo P(z)
import numpy as np, math
def test(z,N,H):
    ps=[p for p in range(2,z+1) if all(p%d for d in range(2,p))]
    P=1
    for p in ps: P*=p
    n=np.arange(P); s=np.ones(P,bool)
    for p in ps: s[n%p==0]=False
    V=np.prod([1-1/p for p in ps])
    cols=[a for a in range(N) if math.gcd(a,N)==1]
    # X_a(t) = #{n in (t,t+H], n = a mod N, survivant}, periodique en t
    ss=np.concatenate([s,s[:H+1]]).astype(np.int64); idx=np.arange(P+H+1)
    X={}
    for a in cols:
        v=np.where(idx%N==a, ss, 0); c=np.concatenate([[0],np.cumsum(v)])
        X[a]=c[np.arange(P)+H+1]-c[np.arange(P)+1]
    res={}
    for a in cols:
        for b in cols:
            if b<=a: continue
            m=N//math.gcd(b-a,N); pf=[p for p in ps if m%p==0]
            Lam=math.log(pf[0]) if len(pf)==1 else 0.0; phim=1
            for p in pf: phim*=p-1
            cov=np.mean(X[a]*X[b])-X[a].mean()*X[b].mean()
            res.setdefault(m,[]).append((cov/X[a].mean(), -V*Lam/phim))
    return V,res
for z,H in ((13,13),(13,60),(17,17),(17,120)):
    V,res=test(z,30,H)
    print(f'z={z} H={H} V={V:.4f}', ' | '.join(f'm={m}: mesure {np.mean([r[0] for r in v]):+.4f} (min {min(r[0] for r in v):+.4f}, max {max(r[0] for r in v):+.4f}) formule {v[0][1]:+.4f}' for m,v in sorted(res.items())))

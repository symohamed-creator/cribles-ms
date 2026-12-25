import numpy as np,sys
from ana import mul,pw,pairs
for f in sys.argv[1:]:
    L=open(f).read().split('\n'); h=int(L[0].split()[1])
    K=np.array([[float(x) for x in l.split()] for l in L[1:10]])
    inv=[i for i in range(8) if max(abs(K[mul(pw[i],u)][mul(pw[i],v)]-K[u][v]) for u,v in pairs)<1e-12*abs(K).max()]
    # Frobenius-type maps u -> c u^3
    fr=[]
    for i in range(8):
        c=pw[i]
        if max(abs(K[mul(c,mul(u,mul(u,u)))][mul(c,mul(v,mul(v,v)))]-K[u][v]) for u,v in pairs)<1e-12*abs(K).max(): fr.append(i)
    print(h,'dilations g^i invariantes:',inv,' u->g^i u^3 invariantes:',fr)

# Vérifie la forme close S_k = 1 − C Σ_F μ²(F)/Φ₂(F) · min(1, q^k/|F|), et S_k → −(k + 1/(q−1))
import json, math
def I(q,d):
    def mu(n):
        r=1;p=2;m=n
        while p*p<=m:
            if m%p==0:
                m//=p
                if m%p==0: return 0
                r=-r
            p+=1
        return -r if m>1 else r
    return sum(mu(e)*q**(d//e) for e in range(1,d+1) if d%e==0)//d
for q,K in ((3,10),(5,6),(7,5)):
    D=60
    # y_j = Σ_{deg F=j} μ²/Φ₂ : coefficients de Π_P (1 + u^d/(q^d−2)), via log-exp
    import numpy as np
    logc=np.zeros(D+1)
    for d in range(1,D+1):
        n=I(q,d); x=1.0/(q**d-2)
        # log(1+x u^d) = Σ_m (-1)^{m+1} x^m u^{dm}/m
        m=1
        while d*m<=D:
            logc[d*m]+=n*((-1)**(m+1))*x**m/m; m+=1
    # exp de la série
    y=np.zeros(D+1); y[0]=1
    for j in range(1,D+1):
        y[j]=sum(i*logc[i]*y[j-i] for i in range(1,j+1))/j
    C=1.0
    for d in range(1,200): C*=(1-1/(q**d-1)**2)**I(q,d)
    obs=json.load(open(f'beta_S.json' if q==3 else f'beta_S_{q}.json'))
    for k in range(1,K+1):
        Sk=1-C*(sum(y[:k+1])+sum(y[j]*q**(k-j) for j in range(k+1,D+1)))
        print(q,k,"forme close %.6f  énumération %.6f  −(k+1/(q−1)) = %.6f"%(Sk,obs[str(k)],-(k+1/(q-1))))

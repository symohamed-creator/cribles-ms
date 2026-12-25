# Vérifie l'identité exacte des criblés : λ = V Σ_{q|P, q≥2} F_H(q)/φ(q)
import numpy as np, math, itertools, cmath
ps=[2,3,5,7,11,13]; P=1
for p in ps: P*=p
V=np.prod([1-1/p for p in ps])
alive=np.array([math.gcd(n,P)==1 for n in range(P)],float)
for H,wname in ((100,'net'),(100,'tri'),(1000,'net')):
    u=(np.arange(H)+0.5)/H; w=np.ones(H) if wname=='net' else 1-np.abs(2*u-1)
    ext=np.concatenate([alive,alive[:H]])
    X=np.correlate(ext,w,'valid')[:P]   # Σ_t w(t) alive(n+t)
    var=X.var(); r0=np.sum(w*w)
    lam_direct=var/(V*r0)
    tot=0
    for k in range(1,len(ps)+1):
        for sub in itertools.combinations(ps,k):
            q=int(np.prod(sub)); phq=int(np.prod([p-1 for p in sub]))
            a=np.array([a for a in range(1,q) if math.gcd(a,q)==1])
            t=np.arange(H)
            Wa=np.abs(np.exp(2j*np.pi*np.outer(a,t)/q)@w)**2
            tot+=Wa.sum()/phq**2
    lam_farey=V*tot/r0
    print(H,wname,lam_direct,lam_farey)

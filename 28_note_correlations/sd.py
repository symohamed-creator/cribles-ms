# Selberg–Delange explicite pour G_f(H) = Σ_{Q≤H} μ²(Q) Π ν/(q−ν) : premiers (κ=1) et jumeaux (κ=2)
import numpy as np, math
M=10**6
s=np.ones(M+1,bool); s[:2]=False
for p in range(2,int(M**.5)+1):
    if s[p]: s[p*p::p]=False
P=np.nonzero(s)[0]
gam=0.5772156649015329; gam1=-0.0728158454836767
def Gf(gfun):
    w=np.ones(M+1); w[0]=0
    for p in P:
        p=int(p); w[p::p]*=gfun(p)
        if p*p<=M: w[p*p::p*p]=0
    return np.cumsum(w)
def logderivs(gfun,kappa,Pmax=10**7):
    # log G(s) = Σ_q [log(1+g q^{-s}) + κ log(1 − q^{-1-s})] ; dérivées en s=0
    s2=np.ones(Pmax+1,bool); s2[:2]=False
    for p in range(2,int(Pmax**.5)+1):
        if s2[p]: s2[p*p::p]=False
    Q=np.nonzero(s2)[0].astype(float)
    g=np.array([gfun(int(q)) for q in Q[:200]]+[gfun(5)*0]*0)  # placeholder
    gq=np.vectorize(gfun)(Q)
    L=np.log(Q)
    a=gq; b=Q**-1.0
    l0=np.sum(np.log1p(a)+kappa*np.log1p(-b))
    # f(s)=log(1+a e^{-sL}) : f' = -aL/(1+a) ; f'' = aL²/(1+a)²
    # h(s)=κ log(1−b e^{-sL}) : h' = κ bL/(1−b) ; h'' = −κ bL²/(1−b)²
    l1=np.sum(-a*L/(1+a)+kappa*b*L/(1-b))
    l2=np.sum(a*L*L/(1+a)**2-kappa*b*L*L/(1-b)**2)
    G0=math.exp(l0); G1=G0*l1; G2=G0*(l2+l1*l1)
    return G0,G1,G2
# premiers
gp=lambda p: 1.0/(p-1)
G=Gf(gp); G0,G1,G2=logderivs(gp,1)
print("κ=1 : G0=%.6f G1=%.6f (Σ ln p/(p(p−1)) = 0.755366)"%(G0,G1))
for H in (10**2,10**3,10**4,10**5,10**6):
    pred=G0*math.log(H)+G1+gam*G0
    print("  H=%.0e G=%.5f  SD=%.5f  écart=%.2e  ×√H=%.3f"%(H,G[H],pred,G[H]-pred,(G[H]-pred)*math.sqrt(H)))
# jumeaux : g(2)=1, g(q)=2/(q−2)
gt=lambda p: 1.0 if p==2 else 2.0/(p-2)
G=Gf(gt); G0,G1,G2=logderivs(gt,2)
c0=G2/2+2*gam*G1+(gam*gam-2*gam1)*G0
print("κ=2 : G0=%.6f (1/(2C2)=%.6f) G1=%.6f G''/2=%.6f"%(G0,1/(2*0.6601618158468696),G1,G2/2))
for H in (10**2,10**3,10**4,10**5,10**6):
    L=math.log(H); pred=G0*L*L/2+(G1+2*gam*G0)*L+c0
    print("  H=%.0e G=%.4f  SD=%.4f  écart=%.2e  ×√H=%.3f"%(H,G[H],pred,G[H]-pred,(G[H]-pred)*math.sqrt(H)))

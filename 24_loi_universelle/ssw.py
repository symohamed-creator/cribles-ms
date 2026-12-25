# Vérifie : Σ_{h≠0} r_w(h) (S(h) − 1) = − r_w(0) [ln H + γ + ln 2π + D_w] + o(H)
import numpy as np, math
C2=0.6601618158468696
def S_arr(M):
    S=np.zeros(M+1); S[2::2]=2*C2
    f=np.ones(M+1)
    spf=np.arange(M+1)
    for p in range(3,M+1,2):
        if spf[p]==p:
            spf[p*p::p]=np.where(spf[p*p::p]==np.arange(p*p,M+1,p),p,spf[p*p::p]) if p*p<=M else 0
            f[p::p]*= (p-1)/(p-2)
    return S*f
g=0.5772156649+math.log(2*math.pi)
for H in (20000,100000,400000):
    S=S_arr(H)
    u=(np.arange(H)+0.5)/H
    for name,w in (('net',np.ones(H)),('triangle',1-np.abs(2*u-1)),('cos2',np.sin(np.pi*u)**2)):
        r=np.correlate(w,w,'full')[H-1:]   # r(h), h=0..H-1
        rho=r/r[0]; drho=-np.diff(rho); y=(np.arange(H-1)+0.5)/H
        D=np.sum(np.log(y)*drho)
        lhs=2*np.sum(r[1:]*(S[1:H]-1))
        pred=-r[0]*(math.log(H)+g+D)
        print(H,name,"rapport",lhs/pred,"écart/r0",(lhs-pred)/r[0])

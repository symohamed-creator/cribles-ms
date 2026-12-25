# λ_z(H) exact par la forme en d :  λ = 1 − V [ Σ_{d≤H} ω(d) Ψ(d/H) + H (1 − Σ_{d≤H} ω(d)/d) ]
# ω(d) = 2 C_z Π_{p|d, p>2} 1/(p−2) pour d pair sans facteur carré z-friable, 0 sinon ; bloc net.
import numpy as np, math, sys
N=int(sys.argv[1]) if len(sys.argv)>1 else 10**7
g=0.5772156649015329
lp=np.zeros(N+1,np.int64)  # plus grand facteur premier
isp=np.ones(N+1,bool); isp[:2]=False
for p in range(2,int(N**.5)+1):
    if isp[p]: isp[p*p::p]=False
P=np.nonzero(isp)[0]
def omega(z):
    w=np.zeros(N+1); w[2::2]=1.0
    for p in P:
        p=int(p)
        if p>z: w[p::p]=0; continue
        if p==2:
            w[4::4]=0; continue
        w[p::p]/=(p-2)
        if p*p<=N: w[p*p::p*p]=0
    Cz=np.prod([1-1/(p-1)**2 for p in P if 3<=p<=z])
    V=np.prod([1-1/p for p in P if p<=z])
    return 2*Cz*w, V
def Psi(t):  # bloc net : dR(d)/H² = t + 2tn − t² n(n+1), n=⌊1/t⌋ ; Ψ = (d r0 + W² − S)/(d r0) = (t + 1 − S/H²)/t
    n=np.floor(1/t); S=t+2*t*n-t*t*n*(n+1)
    return np.where(t>=1,1/t,(t+1-S)/t)
out={}
for z in (1000,10000,100000):
    w,V=omega(z); d=np.arange(N+1,dtype=float); d[0]=1
    cw=np.cumsum(w/d)
    res=[]
    for e in np.arange(2,math.log10(N)+1e-9,0.25):
        H=int(round(10**e)); dd=np.arange(1,H+1)
        s=np.sum(w[1:H+1]*Psi(dd/H))+H*(1-cw[H])
        res.append((H,1-V*s))
    out[z]=(V,res)
    print("z=%d V=%.5f "%(z,V)+" ".join("%.0e:%.4f"%(H,l) for H,l in res if abs(math.log10(H)-round(math.log10(H)))<1e-6))
np.save("exact.npy",out,allow_pickle=True)

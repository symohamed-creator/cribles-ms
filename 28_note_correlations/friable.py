# G_z(H) = Σ_{Q≤H, P+(Q)≤z} μ²(Q)/φ(Q)  vs  ln z ∫_0^u ρ + c1 ρ(u),  u = ln H/ln z
import numpy as np, math
M=10**7
spf=np.zeros(M+1,np.int64)
for p in range(2,M+1):
    if spf[p]==0:
        spf[p::p]=np.where(spf[p::p]==0,p,spf[p::p])
# Dickman rho on grid
du=1e-4; U=8; n=int(U/du)+1; rho=np.ones(n)
for i in range(int(1/du)+1,n):
    u=i*du; rho[i]=rho[i-1]-du*rho[i-int(1/du)]/u
crho=np.cumsum(rho)*du
c1=0.5772156649+0.7553666110
def run(z):
    # weights μ²/φ restricted to z-friable, built multiplicatively via largest prime factor
    w=np.zeros(M+1); w[1]=1.0
    P=[p for p in range(2,z+1) if spf[p]==p]
    # sieve: w[n]=Π 1/(p-1) for squarefree z-friable n
    w=np.ones(M+1); w[0]=0
    bad=np.zeros(M+1,bool)
    for p in range(2,M+1) if False else []: pass
    for p in np.nonzero(spf==np.arange(M+1))[0]:
        p=int(p)
        if p<2: continue
        if p<=z:
            w[p::p]/= (p-1)
            if p*p<=M: w[p*p::p*p]=0
        else:
            w[p::p]=0
    G=np.cumsum(w)
    print("z =",z,"  total Π p/(p−1) =",round(float(np.prod([p/(p-1) for p in P])),4),"e^γ ln z =",round(math.exp(0.5772156649)*math.log(z),4))
    for u in (0.5,1,1.5,2,2.5,3,3.5):
        H=int(z**u)
        if H>M: break
        i=int(round(u/du)); Pz=float(np.prod([p/(p-1) for p in P])); pred=Pz*math.exp(-0.5772156649)*crho[i]+c1*rho[i]
        print("   u=%.1f H=%9d G=%.4f  prévu %.4f  écart %+.4f"%(u,H,G[H],pred,G[H]-pred))
for z in (30,100,1000): run(z)

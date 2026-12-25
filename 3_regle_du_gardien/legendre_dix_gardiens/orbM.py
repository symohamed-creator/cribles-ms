# Toutes les orbites de triplets cousins par q dans la roue N = M·q : kappa, puis ajustement kappa = base + A·J.
import sys,itertools,json
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
q=int(sys.argv[1]); M=int(sys.argv[2]); N=M*q; m=int(sys.argv[3])
def psi(a): a%=q; return 0 if a==0 else (1 if pow(a,(q-1)//2,q)==1 else -1)
def J(u,v): return sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
def key(c1,c2):
    ks=[]
    for x,y,z in itertools.permutations((0,c1,c2)):
        for s in (1,-1): ks.append(((s*(y-x))%N,(s*(z-x))%N))
    return min(ks)
vals={}; mult={}
for u in range(1,q):
    for v in range(1,q):
        if u==v: continue
        k=key(M*u,M*v); mult[k]=mult.get(k,0)+1
for k in sorted(mult):
    vals[k]=runf(N,k[0],k[1],N*m)[0]; print(k,J(k[0],k[1]),mult[k],round(vals[k],5),flush=True)
import numpy as np
x=np.array([J(k[0],k[1]) for k in vals],float); y=np.array([vals[k] for k in vals]); w=np.array([mult[k] for k in vals],float)
xm=(w*x).sum()/w.sum(); ym=(w*y).sum()/w.sum(); A=(w*(x-xm)*(y-ym)).sum()/(w*(x-xm)**2).sum(); res=y-(ym+A*(x-xm))
r2=1-(w*res**2).sum()/(w*(y-ym)**2).sum()
print(f"q={q} M={M} orbites={len(vals)} moyenne={ym:.5f} A={A:.6f} R2={r2:.4f} residu max={abs(res).max():.5f}")

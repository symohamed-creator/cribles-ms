import numpy as np,sys,cmath
def mul(x,y):
    a,b=x%3,x//3;c,d=y%3,y//3
    return ((a*c-b*d)%3)+3*((a*d+b*c)%3)
def add(x,y): return (x%3+y%3)%3+3*((x//3+y//3)%3)
neg=lambda x:((-(x%3))%3)+3*((-(x//3))%3)
g=4; pw=[1]
for i in range(7): pw.append(mul(pw[-1],g))
lg={pw[i]:i for i in range(8)}
psi=lambda s:0 if s==0 else (1 if lg[s]%2==0 else -1)
def J(u,v): return sum(psi(s)*psi(add(s,u))*psi(add(s,v)) for s in range(9))
pairs=[(u,v) for u in range(1,9) for v in range(1,9) if u!=v]
if __name__=="__main__":
 for f in sys.argv[1:]:
     L=open(f).read().split('\n'); h=int(L[0].split()[1])
     K=np.array([[float(x) for x in l.split()] for l in L[1:10]])
     k=np.array([K[u][v] for u,v in pairs]); base=k.mean()
     # composantes de dilatation
     comp=[]
     for j in range(8):
         c=[]
         for u,v in pairs:
             s=0
             for i in range(8):
                 lam=pw[i]; s+=cmath.exp(-2j*cmath.pi*j*i/8)*K[mul(lam,u)][mul(lam,v)]
             c.append(s/8)
         comp.append(np.array(c))
     nrm=[np.sqrt(np.mean(abs(c)**2)) for c in comp]
     Jv=np.array([J(u,v) for u,v in pairs],float)
     c4=comp[4].real; A=(c4@Jv)/(Jv@Jv); expl=1-np.sum((c4-A*Jv)**2)/np.sum(c4**2)
     mir=max(abs(K[u][v]-K[neg(u)][neg(v)]) for u,v in pairs)
     print(f"h={h} base={base:.6f} |k1-base|={np.sqrt(np.mean((comp[0].real-base)**2)):.2e} norms k=1..7:",' '.join(f"{x:.2e}" for x in nrm[1:]),f" A={A:.4e} J-part of k4 {100*expl:.2f}% mirror {mir:.1e}")

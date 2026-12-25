import numpy as np, cmath, sys, math
def setup(l,c):
    def mul(x,y):
        a,b=x%l,x//l; e,d=y%l,y//l
        return ((a*e+c*b*d)%l)+l*((a*d+b*e)%l)
    def add(x,y): return (x%l+y%l)%l+l*((x//l+y//l)%l)
    m=l*l-1
    for g in range(1,l*l):
        x=1; s=set()
        for i in range(m): s.add(x); x=mul(x,g)
        if len(s)==m: break
    pw=[1]
    for i in range(m-1): pw.append(mul(pw[-1],g))
    lg={pw[i]:i for i in range(m)}
    psi=lambda s:0 if s==0 else (1 if lg[s]%2==0 else -1)
    return mul,add,pw,lg,psi,m
def analyse(f,l,c):
    mul,add,pw,lg,psi,m=setup(l,c)
    L=open(f).read().split('\n'); D=int(L[0].split()[5])
    K=np.array([[float(x) for x in r.split()] for r in L[1:1+l*l]])
    pairs=[(u,v) for u in range(1,l*l) for v in range(1,l*l) if u!=v]
    base=np.mean([K[u][v] for u,v in pairs])
    out={}
    for j in range(m):
        if j % (l-1): continue   # seules les composantes paires (le miroir et les scalaires tuent les autres)
        comp=np.array([sum(cmath.exp(-2j*math.pi*j*i/m)*K[mul(pw[i],u)][mul(pw[i],v)] for i in range(m))/m for u,v in pairs])
        out[j]=np.sqrt(np.mean(abs(comp if j else comp-base)**2))
    Jv=np.array([sum(psi(s)*psi(add(s,u))*psi(add(s,v)) for s in range(l*l)) for u,v in pairs],float)
    return D,base,out
l=int(sys.argv[1]); c=int(sys.argv[2])
for f in sys.argv[3:]:
    D,base,out=analyse(f,l,c)
    m=l*l-1
    print(f"D={D} h={D+l} base={base:.6f}", ' '.join(f"j{j}(ord {m//math.gcd(j,m)}):{v:.2e}" for j,v in out.items()))

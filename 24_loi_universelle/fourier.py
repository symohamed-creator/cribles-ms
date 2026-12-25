# Vérifie : (1/φ(N)) Σ_χ χ(c) ln cond χ = A(N) si c≡1, −Λ(m)/φ(m) sinon, m = N/pgcd(c−1,N)
import cmath, math
from math import gcd, log
def fac(n):
    f={};p=2
    while p*p<=n:
        while n%p==0: f[p]=f.get(p,0)+1; n//=p
        p+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def phi(n):
    r=n
    for p in fac(n): r=r//p*(p-1)
    return r
def Lam(m):
    f=fac(m)
    return log(list(f)[0]) if len(f)==1 else 0.0
def chars(N):
    U=[a for a in range(1,N) if gcd(a,N)==1] if N>1 else [0]
    # caractères par table : on construit via générateurs du groupe (méthode brute : homomorphismes)
    # brute : discrete log sur une base de générateurs trouvée gloutonnement
    gens=[];orders=[];sub={1}
    def span(gs):
        S={1}
        for g in gs:
            T=set(S); x=g
            while True:
                new={s*x%N for s in S}
                if new<=T: break
                T|=new; x=x*g%N
            S=T
        return S
    # décomposition en produit direct : utiliser facteurs premiers via CRT
    res=[]
    f=fac(N)
    # caractères de chaque Z/p^k puis produit
    local=[]
    for p,k in f.items():
        q=p**k
        Uq=[a for a in range(1,q) if a%p]
        lc=[]
        if p==2 and k>=3:
            # (Z/2^k)* = <-1> x <5>
            o=2**(k-2)
            dl={}
            for s in (0,1):
                x=1
                for t in range(o):
                    dl[((-1)**s*x)%q]=(s,t); x=x*5%q
            for e1 in (0,1):
                for e2 in range(o):
                    lc.append({a:cmath.exp(2j*math.pi*(e1*dl[a][0]/2+e2*dl[a][1]/o)) for a in Uq})
        else:
            o=len(Uq)
            g=next(g for g in Uq if len({pow(g,i,q) for i in range(o)})==o)
            dl={pow(g,i,q):i for i in range(o)}
            for e in range(o):
                lc.append({a:cmath.exp(2j*math.pi*e*dl[a]/o) for a in Uq})
        # conducteur local
        lc2=[]
        for ch in lc:
            c=q
            for j in range(k,-1,-1):
                d=p**j
                if all(abs(ch[a]-1)<1e-9 for a in Uq if a%d==1%d): c=d
                else: break
            lc2.append((ch,c))
        local.append((q,lc2))
    import itertools
    U=[a for a in range(1,N) if gcd(a,N)==1]
    out=[]
    for combo in itertools.product(*[l[1] for l in local]):
        cond=1
        for (ch,c) in combo: cond*=c
        val={a:1 for a in U}
        for (q,_),(ch,c) in zip(local,combo):
            for a in U: val[a]*=ch[a%q]
        out.append((val,cond))
    return U,out
worst=0
for N in list(range(3,80))+[90,96,105,108,120,126,128,144,150,210,216,250,256,270,330,420]:
    U,ch=chars(N); ph=phi(N)
    A=sum(log(c) for _,c in ch)/ph
    for c in U:
        s=sum(v[c]*log(cd) for v,cd in ch).real/ph
        m=N//gcd(c-1,N)
        pred=A if c==1 else -Lam(m)/phi(m)
        worst=max(worst,abs(s-pred))
    # A(N) = ln N − Σ ln q/(q−1) ?
    Af=log(N)-sum(log(p)/(p-1) for p in fac(N))
    worst=max(worst,abs(A-Af))
print("écart max",worst)

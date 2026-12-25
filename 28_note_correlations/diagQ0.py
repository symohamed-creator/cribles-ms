# Terme du conducteur dans F_3[T], classe par classe :
# Σ_{g ∈ V_k, g ≡ c (Q0), g ≠ 0} (S^{(Q0)}(g) − 1)  =?  − (Φ(Q0)/|Q0|) Λ(m)/Φ(m),  m = Q0/pgcd(c, Q0)
import itertools, math, sys
q=3
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%q
    return r
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def pmod(a,b):
    a=trim(a); b=trim(b); inv=pow(b[-1],q-2,q)
    while len(a)>=len(b):
        c=(a[-1]*inv)%q; s=len(a)-len(b)
        for i in range(len(b)): a[s+i]=(a[s+i]-c*b[i])%q
        a=trim(a)
    return a
def code(a):
    c=0
    for x in reversed(a): c=c*q+x
    return c
def decode(c,n):
    return [(c//q**i)%q for i in range(n)]
def I(d):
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
K=int(sys.argv[1])
gard=[[0,1],[2,1],[1,1],[1,0,1]]   # T, T−1, T−2, T²+1
irr=[]
for d in range(1,K):
    for t in itertools.product(range(q),repeat=d):
        f=list(t)+[1]
        if all(pmod(f,p)!=[] for p in irr if 2*(len(p)-1)<=d): irr.append(f)
def run(G):
    Q0=[1]
    for P in G: Q0=mul(Q0,P)
    dQ=len(Q0)-1; NQ=q**dQ; PhiQ=1
    for P in G: PhiQ*=q**(len(P)-1)-1
    C=1.0
    for d in range(1,80): C*=(1-1/(q**d-1)**2)**I(d)
    for P in G: C/=(1-1/(q**(len(P)-1)-1)**2)
    N=q**K; fac=[1.0]*N
    for P in irr:
        if P in G: continue
        dP=len(P)-1; mP=q**dP
        for t in itertools.product(range(q),repeat=K-dP):
            m=list(t)
            if not any(m): continue
            fac[code(trim(mul(P,m)))]*=(mP-1)/(mP-2)
    sums={}
    for c in range(1,N):
        g=decode(c,K); r=code(pmod(g,Q0)) if True else 0
        sums[r]=sums.get(r,0.0)+C*fac[c]-1
    d0=dQ; m=K-d0; delta=PhiQ/NQ
    A=d0-sum((len(P)-1)/(q**(len(P)-1)-1) for P in G)
    pred=1-delta*(m+1+1/(q-1)+sum((len(P)-1)/(q**(len(P)-1)-1) for P in G))
    tot=sum(sums.values())
    predtot=1-delta*(K+q/(q-1)+sum((len(P)-1)/(q**(len(P)-1)-1) for P in G))
    print("Q0 deg",d0,"k",K,"diag %.6f prévu %.6f écart %.1e | total %.6f prévu %.6f"%(sums.get(0,0),pred,sums.get(0,0)-pred,tot,predtot))
for G in ([gard[0]],[gard[0],gard[1]],[gard[0],gard[3]],gard): run(G)

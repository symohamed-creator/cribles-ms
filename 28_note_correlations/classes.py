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
    # prévision
    worst=0; rows=[]
    for r,v in sorted(sums.items()):
        if r==0: continue
        rr=decode(r,dQ)
        # m = Q0 / pgcd(r, Q0) : gardiens qui ne divisent pas r
        notdiv=[P for P in G if pmod(rr,P)!=[]]
        if len(notdiv)==1:
            P=notdiv[0]; dP=len(P)-1; pred=-(PhiQ/NQ)*dP/(q**dP-1)
        else: pred=0.0
        worst=max(worst,abs(v-pred)); rows.append((r,v,pred))
    print("Q0 de degré",dQ,"k =",K,": écart max à la prévision",worst)
    for r,v,p in rows[:6]: print("   classe",r,"%.6f"%v,"prévu %.6f"%p)
run([gard[0],gard[1]])
run([gard[0],gard[3]])
run(gard)

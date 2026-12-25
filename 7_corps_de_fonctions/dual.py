# Formule duale exacte (sommes de caractères) pour K(u,v) dans F_q[t], vérifiée sur la série singulière tronquée
# aux irréductibles de degré ≤ L (toutes les sommes deviennent finies).
import itertools, cmath, sys
q=int(sys.argv[1]); h=int(sys.argv[2]); P=tuple(int(x) for x in sys.argv[3].split(','))+(1,); L=int(sys.argv[4])
k=len(P)-1; m=h-k
def tr(a):
    a=list(a)
    while a and a[-1]%q==0: a.pop()
    return tuple(x%q for x in a)
def add(a,b): return tr([(x+y) for x,y in itertools.zip_longest(a,b,fillvalue=0)])
def neg(a): return tr([-x for x in a])
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    if not a or not b: return ()
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return tr(r)
def dm(a,b):
    a=list(a); qt=[0]*max(1,len(a)-len(b)+1); inv=pow(b[-1],-1,q)
    while len(tr(a))>=len(b):
        a=list(tr(a)); c=a[-1]*inv%q; s=len(a)-len(b); qt[s]=c
        for i in range(len(b)): a[s+i]-=c*b[i]
    return tr(qt),tr(a)
def deg(a): return len(a)-1
def gcd(a,b):
    while b: a,b=b,dm(a,b)[1]
    return a
mons=lambda d:[tuple(c)+(1,) for c in itertools.product(range(q),repeat=d)]
def isirr(f): return all(dm(f,g)[1]!=() for d in range(1,deg(f)//2+1) for g in mons(d))
primes=[f for d in range(1,L+1) for f in mons(d) if isirr(f) and f!=P]
Q=lambda f:q**deg(f)
# --- côté direct : K_L(u,v) par force brute
def nu3(g1,g2,R):
    return len({dm(x,R)[1] for x in [(),g1,g2]})
def S3(g1,g2):
    s=1.0
    for R in primes: s*=(1-nu3(g1,g2,R)/Q(R))/(1-1/Q(R))**3
    return s
def S2(g):
    s=1.0
    for R in primes: s*=(1-(1 if dm(g,R)[1]==() else 2)/Q(R))/(1-1/Q(R))**2
    return s
box=[tr(c) for c in itertools.product(range(q),repeat=h)]
res=[tr(c) for c in itertools.product(range(q),repeat=k)]
cls={g:dm(g,P)[1] for g in box}
Kd={}
for g1 in box:
    for g2 in box:
        u,v=cls[g1],cls[g2]
        if not u or not v or u==v: continue
        E=S3(g1,g2)-S2(g1)-S2(g2)-S2(sub(g1,g2))+2
        Kd[(u,v)]=Kd.get((u,v),0)+E/q**h
# --- côté dual
def ephase(x):  # e(x/P) pour deg x < k : coefficient de t^{k-1}
    x=dm(x,P)[1]; c=x[k-1] if len(x)>=k else 0
    return cmath.exp(2j*cmath.pi*c/q)
sqf=[()]
rs=[(1,)]
for n in range(1,len(primes)+1):
    for S in itertools.combinations(primes,n):
        r=(1,)
        for R in S: r=mul(r,R)
        rs.append(r)
mu={r:(-1)**sum(1 for R in primes if dm(r,R)[1]==()) for r in rs}
phi={}
for r in rs:
    p=1.0
    for R in primes:
        if dm(r,R)[1]==(): p*=Q(R)-1
    phi[r]=p
def adm(r):  # (a, c) admissibles : b = aP mod r de degré < deg r - m, (a,r)=1
    out=[]
    for a in [tr(c) for c in itertools.product(range(q),repeat=deg(r))]:
        if not a or gcd(a,r)!=(1,) and deg(gcd(a,r))>0: continue
        if deg(r)==0: continue
        b=dm(mul(a,P),r)[1]
        if deg(b) < deg(r)-m:
            c=dm(sub(mul(a,P),b),r)[0]; out.append((a,c))
    return out
A={r:adm(r) for r in rs if r!=(1,)}
def monic(f): inv=pow(f[-1],-1,q); return tr([x*inv for x in f])
W={}
for r2 in A:
    for r3 in A:
        D=mul(r2,r3)
        for a2,c2 in A[r2]:
            for a3,c3 in A[r3]:
                N=neg(add(mul(a2,r3),mul(a3,r2))); g=monic(gcd(N,D)) if N else D
                r1=monic(dm(D,g)[0])
                if r1==(1,) or r1 not in mu: continue
                w=mu[r1]*mu[r2]*mu[r3]/(phi[r1]*phi[r2]*phi[r3])
                W[(c2,c3)]=W.get((c2,c3),0)+w
ph={(c,u):ephase(mul(c,u)) for c in res+[()] for u in res}
Kdual={uv:q**(h-2*k)*sum(w*ph[(c2,uv[0])]*ph[(c3,uv[1])] for (c2,c3),w in W.items()).real for uv in Kd}
err=max(abs(Kd[x]-Kdual[x]) for x in Kd); sc=max(abs(Kd[x]) for x in Kd)
print(f"q={q} h={h} P={P} L={L} : {len(primes)} irréductibles, max|K| = {sc:.3e}, écart max direct/dual = {err:.2e}")

# 3. β dans F_3[T] : somme exacte des séries singulières sur un sous-espace, Var/(δ q^k) = 1 + δ (S_k − 1)
import itertools, math, json
import sys
q=int(sys.argv[1])
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%q
    return r
def code(a):
    c=0
    for x in reversed(a): c=c*q+x
    return c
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
K=int(sys.argv[2])
irr=[]
for d in range(1,K):
    for t in itertools.product(range(q),repeat=d):
        f=list(t)+[1]
        if all(pmod(f,p)!=[] for p in irr if 2*(len(p)-1)<=d): irr.append(f)
C=1.0
for d in range(1,80): C*=(1-1/(q**d-1)**2)**I(d)
N=q**K
fac=[1.0]*N
for P in irr:
    dP=len(P)-1; mP=q**dP
    for t in itertools.product(range(q),repeat=K-dP):
        m=list(t)
        if not any(m): continue
        g=trim(mul(P,m))
        fac[code(g)]*=(mP-1)/(mP-2)
S={}
for k in range(1,K+1):
    tot=0.0
    for c in range(1,q**k): tot+=C*fac[c]-1
    S[k]=tot
    print(k,"S_k = %.5f"%tot)
json.dump(S,open('beta_S_%d.json'%q,'w'))

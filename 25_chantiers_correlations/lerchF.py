# Vérifie G(M) = Σ_{s premier à M, deg s < deg M} (deg M − 1 − deg s) = Φ(M)/(q−1) − Λ(M)
import itertools, math
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def pmod(a,b,q):
    a=trim(a); b=trim(b); inv=pow(b[-1],q-2,q)
    while len(a)>=len(b):
        c=(a[-1]*inv)%q; s=len(a)-len(b)
        for i in range(len(b)): a[s+i]=(a[s+i]-c*b[i])%q
        a=trim(a)
    return a
def gcd(a,b,q):
    a=trim(a); b=trim(b)
    while b: a,b=b,pmod(a,b,q)
    return a
def mul(a,b,q):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%q
    return r
q=3
cases={'T':([[0,1]],), 'T²+1':([[1,0,1]],), 'T(T−1)':([[0,1],[2,1]],), 'T(T²+1)':([[0,1],[1,0,1]],), 'T(T−1)(T−2)(T²+1)':([[0,1],[2,1],[1,1],[1,0,1]],),'T³−T+1':([[1,2,0,1]],)}
for name,(fs,) in cases.items():
    M=[1]
    for f in fs: M=mul(M,f,q)
    mu=len(M)-1; Phi=1
    for f in fs: Phi*=q**(len(f)-1)-1
    Lam=(len(fs[0])-1) if len(fs)==1 else 0
    G=0
    for t in itertools.product(range(q),repeat=mu):
        s=trim(list(t))
        if not s: continue
        if len(gcd(M,s,q))==1: G+=mu-1-(len(s)-1)
    print(name,"G =",G," prévu",Phi/(q-1)-Lam)

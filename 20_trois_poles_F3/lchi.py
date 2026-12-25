# Verifie : pour chi pair primitif modulo P = T^2+1 (ordre 4 ou psi), sum_{r unitaire, deg r = k} mu(r) chi(r) = 1,
# c'est-a-dire 1/L(u,chi) = 1/(1-u) : L(u,chi) = 1 - u, sans zero de Weil.
import itertools, cmath
p=3
def trim(a):
    while a and a[-1]==0: a.pop()
    return a
def divmod_(a,b):
    a=a[:]; q=[0]*max(1,len(a)-len(b)+1); inv=pow(b[-1],p-2,p)
    while len(a)>=len(b) and a:
        c=a[-1]*inv%p; d=len(a)-len(b); q[d]=c
        for i,y in enumerate(b): a[i+d]=(a[i+d]-c*y)%p
        trim(a)
    return trim(q),a
irr={}
def monics(d): return [list(c)+[1] for c in itertools.product(range(p),repeat=d)]
def is_irr(f):
    d=len(f)-1
    return all(divmod_(f,g)[1] for e in range(1,d//2+1) for g in monics(e))
def mu(f):
    # mu par factorisation naive
    f=f[:]; k=0
    for e in range(1,len(f)):
        for g in monics(e):
            if not is_irr(g): continue
            q,r=divmod_(f,g)
            if not r:
                f=q; k+=1
                if not divmod_(f,g)[1]: return 0
        if len(f)==1: break
    return (-1)**k
def res(f): # f(i) avec i^2=-1, code (a,b)
    a=b=0
    for n,c in enumerate(f):
        m=n%4
        if m==0: a+=c
        elif m==1: b+=c
        elif m==2: a-=c
        else: b-=c
    return (a%3,b%3)
def mul9(x,y): return ((x[0]*y[0]-x[1]*y[1])%3,(x[0]*y[1]+x[1]*y[0])%3)
g=(1,1); lg={}; x=(1,0)
for i in range(8): lg[x]=i; x=mul9(x,g)
for k in (2,4):
    chi=lambda f: 0 if res(f)==(0,0) else cmath.exp(2j*cmath.pi*k*lg[res(f)]/8)
    print('chi d ordre',8//k,[round(sum(mu(f)*chi(f) for f in monics(d)).real,6) for d in range(0,6)])

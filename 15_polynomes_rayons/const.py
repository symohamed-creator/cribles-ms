import math, numpy as np
def primes(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return np.nonzero(s)[0]
P=primes(2000000)
F=[lambda n:n*n+1, lambda n:n*n+n+41, lambda n:n*n+n+1, lambda n:n**3+2]
names=['n²+1','n²+n+41','n²+n+1','n³+2']
X=[10**8,10**8,10**8,2500000]
def omega(fi,p):
    r=np.arange(p,dtype=object) if p<50 else None
    return sum(1 for x in range(p) if F[fi](x)%p==0)
def omega_fast(fi,p):
    x=np.arange(p,dtype=np.int64)
    if fi==3: v=(x*x%p*x+2)%p
    elif fi==0: v=(x*x+1)%p
    elif fi==1: v=(x*x+x+41)%p
    else: v=(x*x+x+1)%p
    return int(np.count_nonzero(v==0))
res={}
for fi in range(4):
    lc=0.0
    for p in P:
        if p<5: continue
        p=int(p)
        if p<20000: w=omega_fast(fi,p)
        else:
            # racines: compter via residus quadratiques / cubiques
            if fi==0: w=2 if p%4==1 else 0
            elif fi in (1,2):
                D=1-4*(41 if fi==1 else 1)
                Dm=D%p
                w=1 if Dm==0 else (2 if pow(Dm,(p-1)//2,p)==1 else 0)
            else:
                # x^3 = -2 : 3 racines si p≡1 mod 3 et -2 cube, 1 si p≡2 mod 3
                if p%3==2: w=1
                else: w=3 if pow((-2)%p,(p-1)//3,p)==1 else 0
        lc+=math.log(1-w/p)-math.log(1-1/p)
    C5=math.exp(lc)
    # classes mod 6
    t=np.linspace(2,X[fi],2000001); ft=t**3+2 if fi==3 else (t*t+1 if fi==0 else (t*t+t+41 if fi==1 else t*t+t+1))
    I=np.trapezoid(1/np.log(ft),t)
    out=[]
    for r in range(6):
        loc=1.0
        for p in (2,3):
            if F[fi](r)%p==0: loc=0.0; break
            loc/= (1-1/p)
        out.append(loc*C5)
    Cf=sum(out)/6
    res[names[fi]]=(Cf,out,I/6)
    print(names[fi],"C_f=%.5f"%Cf," C_r:",["%.4f"%c for c in out]," prevu/classe:",["%.0f"%(c*I/6) for c in out])
import json; json.dump(res,open('const.json','w'))

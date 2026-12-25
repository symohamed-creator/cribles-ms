import numpy as np, sys
from math import isqrt
L=2_000_000
s=np.ones(L+1,bool); s[:2]=False
for i in range(2,isqrt(L)+1):
    if s[i]: s[i*i::i]=False
P=np.nonzero(s)[0]
def sqrtmod(a,p):
    # Tonelli-Shanks
    a%=p
    if a==0: return 0
    if pow(a,(p-1)//2,p)!=1: return None
    if p%4==3: return pow(a,(p+1)//4,p)
    q,ss=p-1,0
    while q%2==0: q//=2; ss+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1: z+=1
    m,c,t,r=ss,pow(z,q,p),pow(a,q,p),pow(a,(q+1)//2,p)
    while t!=1:
        i,t2=0,t
        while t2!=1: t2=t2*t2%p; i+=1
        b=pow(c,1<<(m-i-1),p); m,c,t,r=i,b*b%p,t*b*b%p,r*b%p
    return r
def reduce(a,b,c):
    while True:
        if c<a: a,c=c,a; b=-b
        if -a<b<=a and not (a==c and b<0): return (a,b,c)
        if b>a or b<=-a:
            k=(a-b)//(2*a); b+=2*k*a; c=(b*b-D)//(4*a)
            continue
        if a==c and b<0: b=-b; return (a,b,c)
cols=[1,7,11,13,17,19,23,29]
out={}
for q in [23,31,47]:
    D=-q
    cnt={}
    for p in P:
        p=int(p)
        if p in (2,3,5) or p==q: continue
        r=sqrtmod(D%p,p)
        if r is None or r==0: continue
        # b with b^2 = D mod 4p, b odd
        b=r if r%2==1 else p-r
        f=reduce(p,b,(b*b-D)//(4*p))
        key=(f[0],abs(f[1]),f[2])
        cnt.setdefault(key,{a:0 for a in cols}); cnt[key][p%30]+=1
    print('D =',D)
    tot={a:sum(cnt[k][a] for k in cnt) for a in cols}
    for k in sorted(cnt):
        print('  forme',k,' total',sum(cnt[k].values()),' part par colonne:',' '.join(f"{cnt[k][a]/tot[a]:.4f}" for a in cols))

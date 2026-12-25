# Contre-exemples à deux facteurs n = p·q (p < q premiers) de la roue r, avec n² ≢ 1 (mod r).
# Descente : q divise le contenu G(p, r) de (x − 1)^p − x^p + 1 modulo x^r − 1, calculé sur Z ; puis on teste le côté p.
import sys, time
from math import gcd
def premiers(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
def mulz(a,b,r,m=None):
    c=[0]*r
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): c[(i+j)%r]+=x*y
    return [v%m for v in c] if m else c
def puiss(e,r,m=None):
    b=[0]*r; b[0]=-1; b[1]=1; res=[0]*r; res[0]=1
    while e:
        if e&1: res=mulz(res,b,r,m)
        e>>=1
        if e: b=mulz(b,b,r,m)
    return res
def contenu(p,r):
    res=puiss(p,r); res[p%r]-=1; res[0]+=1; g=0
    for c in res: g=gcd(g,c)
    return g
def cote(e,n,r,m):          # (x-1)^e == x^n - 1 modulo (m, x^r - 1) ?
    res=puiss(e,r,m); t=[0]*r; t[0]=(m-1)%m; t[n%r]=(t[n%r]+1)%m
    return res==t
def fact(n):
    f=[]; d=2
    while d*d<=n and d<3*10**6:
        while n%d==0: f.append(d); n//=d
        d+=1 if d==2 else 2
    if n>1:
        f.append(n)
        if n>9*10**12: GROS.append(n)
    return f
GROS=[]
B=int(sys.argv[1]); r=int(sys.argv[2]); t0=time.time(); cand=0; triv=0; vrais=[]; maxg=0
for p in premiers(B):
    if p==2 or p==r: continue
    g=contenu(p,r)
    for q in set(fact(g)):
        if q<=p: continue
        cand+=1; n=p*q
        if (n*n)%r==1: triv+=1; continue
        if cote(q,n,r,p): vrais.append((p,q))
print(f"roue {r} : p < {B} ; premiers q > p divisant le contenu : {cand}, dont {triv} avec n² ≡ 1 (mod {r}) ; contre-exemples p·q avec n² ≢ 1 : {vrais}  ; restes non certifiés : {len(GROS)}  ({time.time()-t0:.0f} s)")

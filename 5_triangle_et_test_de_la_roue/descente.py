# Descente de Frobenius : pour n sans facteur carré, n passe la roue r  <=>  pour chaque premier p | n,
#   (x − 1)^(n/p) = x^(n/p) − 1  modulo (p, x^r − 1).
# Vérification directe contre le test complet, sur tous les n sans facteur carré impairs jusqu'à une borne, et pour plusieurs r.
import sys
def facteurs(n):
    f=[];d=2
    while d*d<=n:
        if n%d==0:
            e=0
            while n%d==0: n//=d; e+=1
            f.append((d,e))
        d+=1
    if n>1: f.append((n,1))
    return f
def mul(a,b,r,m):
    c=[0]*r
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: c[(i+j)%r]=(c[(i+j)%r]+x*y)%m
    return c
def passe(n,r,m,e=None):
    e=n if e is None else e
    u=[0]*r; u[0]=m-1; u[1]=1
    res=[0]*r; res[0]=1%m; b=u
    while e:
        if e&1: res=mul(res,b,r,m)
        b=mul(b,b,r,m); e>>=1
    t=[0]*r; t[0]=(m-1)%m; t[e if False else (n%r)]=(t[n%r]+1)%m
    return res==t
tot=acc=0
for r in (3,5,7,11,13):
    for n in range(9,6001,2):
        if n%r==0: continue
        f=facteurs(n)
        if len(f)<2 or any(e>1 for _,e in f): continue
        direct=passe(n,r,n)
        desc=all(passe(n//p,r,p) for p,_ in f)
        assert direct==desc,(n,r)
        tot+=1; acc+=direct
print("n sans facteur carré, composés, impairs, jusqu'à 6000, roues 3 à 13 :",tot,"cas, dont",acc,"acceptés par la roue ; descente et test direct d'accord partout")

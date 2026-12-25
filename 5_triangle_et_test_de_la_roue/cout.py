# Coût comparé : le test de la roue et AKS (version de 2004), en multiplications modulo n avec la multiplication ordinaire des polynômes.
import math,time
from math import comb,gcd
def premiers(B):
    s=bytearray([1])*(B+1); s[:2]=b'\0\0'
    for i in range(2,int(B**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(B+1) if s[i]]
PR=premiers(200000)
def roue_r(n):
    for p in PR[1:]:
        if n%p and pow(n,2,p)!=1: return p
def test(n):
    r=roue_r(n); b=[0]*r; b[0]=n-1; b[1]=1; a=[0]*r; a[0]=1
    def mul(u,v):
        t=[0]*r
        for i,x in enumerate(u):
            if x:
                for j,y in enumerate(v): t[(i+j)%r]+=x*y
        return [z%n for z in t]
    e=n
    while e:
        if e&1: a=mul(a,b)
        b=mul(b,b); e>>=1
    w=[0]*r; w[n%r]=1; w[0]=(w[0]-1)%n
    return a==w,r
def aks_r(n):
    L=math.log2(n)**2
    r=2
    while True:
        if gcd(r,n)==1:
            k=1; x=n%r
            while x!=1 and k<=L: x=x*n%r; k+=1
            if k>L: return r
        r+=1
def phi(m):
    f=m; x=m; p=2
    while p*p<=x:
        if x%p==0:
            while x%p==0: x//=p
            f-=f//p
        p+=1
    if x>1: f-=f//x
    return f
for nom,n in [('2³² − 5',2**32-5),('2⁶¹ − 1',2**61-1),('2¹²⁷ − 1',2**127-1)]:
    t=time.time(); ok,r=test(n); dt=time.time()-t
    pas=n.bit_length()+bin(n).count('1')
    c1=pas*r*r
    ra=aks_r(n); na=int(math.sqrt(phi(ra))*math.log2(n)); c2=na*pas*ra*ra
    print(nom,'| chiffres',len(str(n)),'| roue r =',r,'| accepte',ok,'| %.3f s'%dt,'| mult roue %.2e'%c1,'| AKS r =',ra,'congruences',na,'mult %.2e'%c2,'| rapport %.1e'%(c2/c1))
# le triangle modulo n : positions qui résistent
for n in [9,15,25,35,49,77,91]:
    print(n,[k for k in range(1,n) if comb(n,k)%n][:12])
# la ligne repliée
for n,r in [(7,5),(13,5),(9,5),(25,7),(35,3),(15,7)]:
    f=[0]*r
    for k in range(n+1): f[k%r]+=comb(n,k)
    print(n,r,[x%n for x in f],'colonne',n%r)
for nom,n in [('2⁵²¹ − 1',2**521-1),('2¹²⁷⁹ − 1',2**1279-1)]:
    t=time.time(); ok,r=test(n); print(nom,'chiffres',len(str(n)),'roue',r,ok,'%.3f s'%(time.time()-t))

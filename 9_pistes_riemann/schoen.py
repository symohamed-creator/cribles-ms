import math,sys
sys.path.insert(0,__import__('os').path.dirname(__file__) or '.')
from nt import primerange, primepi
g=0.5772156649015329
def li(x):
    L=math.log(x); s=0; t=1.0
    for k in range(1,400):
        t*=L/k; s+=t/k
        if t/k<1e-17*s: break
    return g+math.log(L)+s
M=lambda x: math.sqrt(x)*math.log(x)/(8*math.pi)
ps=primerange(53,1400)
# certification
tot=0; cert1=0; cert4=0; ex=[]
for p,q in zip(ps,ps[1:]):
    lo=li(q*q)-li(p*p)-M(q*q)-M(p*p)
    tot+=1
    if lo>=1: cert1+=1
    if lo>=4: cert4+=1; ex.append((p,q,round(lo,1)))
print(tot,cert1,cert4,ex[:12],ex[-5:])
# exemples a la main
for p,q in [(53,59),(97,101),(113,127),(1327,1361)]:
    a=li(q*q)-li(p*p); m=M(q*q)+M(p*p)
    print(p,q,'li diff',round(a,1),'marge',round(m,1),'vrai',primepi(q*q)-primepi(p*p) if q*q<2e6 else '-')
# per column at 1e6 vs margin
print('---')
ps=primerange(53,1999990)
import bisect
res={}
lastgap2=None; mingap={}
c=0;tot=0;bound=[1000,10000,100000,1000000,1999990]; bi=0
for p,q in zip(ps,ps[1:]):
    tot+=1
    lo=li(q*q)-li(p*p)-M(q*q)-M(p*p)
    if lo>=4: c+=1
    if q-p==2 and lo>=4: lastgap2=p
    if p>bound[bi]: print('p<',bound[bi],'part certifiee',round(c/tot,3)); bi+=1
print('dernier jumeau certifie',lastgap2)
for P in [1000,10**4,10**5,10**6]:
    print(P,'ecart requis ~',round(math.log(P)**2/(2*math.pi),1),'ecart moyen',round(math.log(P),1))

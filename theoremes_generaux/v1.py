from math import gcd, comb, log, isqrt
from nt import *
def phi(n): 
    r=n
    for p in factorint(n): r=r//p*(p-1)
    return r
W_list=[6,30,210,2310]
# D1a
ok=True
for W in W_list:
    cols=[r for r in range(1,W) if gcd(r,W)==1]
    cnt=0
    for x in range(1,5000):
        if gcd(x,W)==1: cnt+=1
        t,s=divmod(x,W)
        if cnt!=t*phi(W)+sum(1 for r in cols if r<=s): ok=False
print("D1a",ok)
# D1b killed daughter
ok=True
for W in [6,30,210]:
    for q in primerange(2,40):
        if W%q==0: continue
        for r in range(1,W):
            if gcd(r,W)!=1: continue
            i=(-r*pow(W,-1,q))%q
            dead=[j for j in range(q) if (r+j*W)%q==0]
            if dead!=[i]: ok=False
print("D1b",ok, (-(1)*pow(30,-1,7))%7)
# D2 two floors
ok=True;bad=[]
for W,q0 in [(6,5),(30,7),(210,11),(2310,13)]:
    om=len(factorint(W))
    for x in range(q0,min(q0**3,20000)):
        F=sum(int(primepi(x//p))-int(primepi(p))+1 for p in primerange(q0,isqrt(x)+1))
        Phi=sum(1 for n in range(1,x+1) if gcd(n,W)==1)
        if int(primepi(x))!=Phi-1-F+om: ok=False;bad.append((W,x))
print("D2",ok,bad[:3])
x=200;print("ex200",[int(primepi(x//p))-int(primepi(p))+1 for p in (7,11,13)], sum(1 for n in range(1,201) if gcd(n,30)==1), primepi(200))
# D3
ok=True
ps=[p for p in range(5,600) if gcd(p,6)==1]
for i,p in enumerate(ps):
    for q in ps[i+1:i+30]:
        m=(q*q-p*p)
        if m%24: ok=False;continue
        m//=24
        a=sum(1 for n in range(p*p,q*q) if n%6==1); b=sum(1 for n in range(p*p,q*q) if n%6==5)
        if a!=4*m or b!=4*m: ok=False
print("D3b",ok)
print("D3c",all((2**p-1)%24==7 for p in range(3,200,2)), all((2**(2**k)+1)%24==17 for k in range(2,12)))

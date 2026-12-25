from nt import *
from math import gcd, comb, log, isqrt, prod
# D4 open classes
def opencount(W,fs):
    return sum(1 for n in range(W) if all(gcd(f(n),W)==1 for f in fs))
def nu(q,fs): return sum(1 for n in range(q) if prod(f(n) for f in fs)%q==0)
fams={'jumeaux':[lambda n:n,lambda n:n+2],'SG':[lambda n:n,lambda n:2*n+1],'cousins':[lambda n:n,lambda n:n+4],'triplet':[lambda n:n,lambda n:n+2,lambda n:n+6],'n2+1':[lambda n:n*n+1],'CG':[lambda n:n,lambda n:(3*n+1)]}
for name,fs in fams.items():
    for W in (30,210,2310):
        pr=prod(q-nu(q,fs) for q in factorint(W))
        oc=opencount(W,fs)
        if pr!=oc: print("FAIL",name,W,pr,oc)
    print(name,[opencount(30,fs)], [n for n in range(30) if all(gcd(f(n),30)==1 for f in fs)][:10], [nu(q,fs) for q in (2,3,5,7)])
# HL twins
s=1.0
for q in primerange(3,10**6): s*=(1-2/q)/(1-1/q)**2
print("2C2",2*s)
# D5 triangle
ok=True
for n in range(2,3001):
    k=next((k for k in range(1,n) if comb(n,k)%n),None)
    sp=min(factorint(n))
    if (k is None)!=isprime(n) or (k is not None and k!=sp): ok=False;print("bad",n,k)
print("D5",ok,[comb(91,k)%91 for k in range(1,8)],[comb(15,k)%15 for k in range(1,4)])
# D7 row sums
for N in (30,210,2310):
    cols=[a for a in range(1,N) if gcd(a,N)==1]
    def beta(a,b):
        m=N//gcd((b-a)%N,N); f=factorint(m)
        return log(m)/(m-1) if len(f)==1 else 0.0
    rows=set(round(sum(beta(a,b) for b in cols if b!=a),9) for a in cols)
    cN=sum((p-2)*log(p)/(p-1) for p in factorint(N))
    print("D7",N,rows,round(cN,9))
a=1;print([(b,30//gcd(b-1,30)) for b in (7,11,13,17,19,23,29)])

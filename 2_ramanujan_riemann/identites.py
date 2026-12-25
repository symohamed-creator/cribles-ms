# Identites exactes pour les cribles MS : serie de Hardy coupee, serie singuliere coupee, diffraction des colonnes vivantes
import cmath, math
from math import gcd
from fractions import Fraction as F
def mu(n):
    r=1;p=2
    while p*p<=n:
        if n%p==0:
            n//=p
            if n%p==0: return 0
            r=-r
        p+=1
    return -r if n>1 else r
def phi(n): return sum(1 for a in range(1,n+1) if gcd(a,n)==1)
def c(q,n):
    g=gcd(q,n); return mu(q//g)*phi(q)//phi(q//g)
for N in [6,30,210,2310]:
    D=[q for q in range(1,N+1) if N%q==0]; ph=phi(N)
    # (a) Hardy coupe
    ok_a=all(sum(F(mu(q)*c(q,n),phi(q)) for q in D)==(F(N,ph) if gcd(n,N)==1 else 0) for n in range(N))
    # (b) serie singuliere coupee = autocorrelation des colonnes vivantes
    viv=[a for a in range(N) if gcd(a,N)==1]; V=set(viv)
    ok_b=all(sum(F(mu(q)**2*c(q,h),phi(q)**2) for q in D)==F(N,ph)**2*F(sum(1 for a in viv if (a+h)%N in V),N) for h in range(N))
    # (c) diffraction des colonnes vivantes : |sum e(ka)|^2/phi^2 a k=a/q
    ok_c=True
    for q in D:
        val=abs(sum(cmath.exp(2j*math.pi*a/q) for a in viv))**2/ph**2
        if abs(val-mu(q)**2/phi(q)**2)>1e-9: ok_c=False
    S2=F(N,ph)**2*F(sum(1 for a in viv if (a+2)%N in V),N)
    print(N,'Hardy coupe:',ok_a,' autocorrelation:',ok_b,' diffraction:',ok_c,' S_N(2) =',S2,float(S2),' N/phi =',float(F(N,ph)))

# constantes C2N, C3N (produits sur les p ne divisant pas N), en precision 40 chiffres (module decimal)
from decimal import Decimal as D, getcontext
import sys, json, os
getcontext().prec=45
def primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
def zeta(s,M=40):
    # Euler-Maclaurin
    from fractions import Fraction
    B=[Fraction(1,6),Fraction(-1,30),Fraction(1,42),Fraction(-1,30),Fraction(5,66),Fraction(-691,2730),Fraction(7,6),Fraction(-3617,510),Fraction(43867,798),Fraction(-174611,330)]
    z=sum(D(1)/D(j)**s for j in range(1,M))
    Md=D(M); z+=Md**(1-s)/(s-1)+Md**(-s)/2
    term=D(s); fact=1
    for k,b in enumerate(B,1):
        # B_{2k}/(2k)! * s(s+1)...(s+2k-2) * M^{-s-2k+1}
        fact=1
        for j in range(1,2*k+1): fact*=j
        prod=D(1)
        for j in range(2*k-1): prod*=(s+j)
        z+=D(b.numerator)/D(b.denominator)/D(fact)*prod*Md**(-s-2*k+1)
    return z
MU={1:1,2:-1,3:-1,5:-1,6:1,7:-1,10:1,11:-1,13:-1,14:1,15:1,17:-1,19:-1,21:1,22:1,23:-1,26:1,29:-1,30:-1,31:-1,33:1,34:1,35:1,37:-1,38:1,39:1,41:-1,42:-1,43:-1,46:1,47:-1,51:1,53:-1,55:1,57:1,58:1,59:-1,61:-1,62:1,65:1,66:-1,67:-1,69:1,70:-1}
CACHE='consts_cache.json'
def base():
    if os.path.exists(CACHE): return json.load(open(CACHE))
    P=10**6; pr=primes(P)
    T={}
    for k in range(2,9):
        Pk=sum(D(mu)/D(m)*zeta(k*m).ln() for m,mu in MU.items() if k*m<=140)
        T[k]=Pk-sum(D(1)/D(p)**k for p in pr)
    l2=D(0);l3=D(0)
    loc={}
    for p in pr:
        x=D(1)/D(p)
        a=(1-2*x).ln()-2*(1-x).ln(); b=(1-3*x).ln()-3*(1-x).ln() if p>3 else D(0)
        if p<100: loc[p]=(str(a),str(b))
        if p>3: l2+=a; l3+=b
    l2+=sum(D(2-2**k)/D(k)*T[k] for k in T); l3+=sum(D(3-3**k)/D(k)*T[k] for k in T)
    r={'l2':str(l2),'l3':str(l3),'loc':{str(p):v for p,v in loc.items()}}   # produits sur p>=5
    json.dump(r,open(CACHE,'w')); return r
def consts_str(N):
    r=base(); l2=D(r['l2']); l3=D(r['l3'])
    loc=dict(r['loc'])
    for p in range(5,N+1):   # facteurs locaux des gardiens ; la table ne va que jusqu'à 100 : calcul direct au-delà
        if N%p==0 and all(p%d for d in range(2,int(p**.5)+1)) and str(p) not in loc:
            x=D(1)/D(p); loc[str(p)]=(str((1-2*x).ln()-2*(1-x).ln()),str((1-3*x).ln()-3*(1-x).ln()))
    for p,(a,b) in loc.items():
        if int(p)>3 and N%int(p)==0: l2-=D(a); l3-=D(b)
    assert N%6==0
    return str(l2.exp())[:32],str(l3.exp())[:32]
def consts(N):
    a,b=consts_str(N); return float(a),float(b)
if __name__=="__main__":
    for N in (6,30,210,2310): print(N,consts_str(N))

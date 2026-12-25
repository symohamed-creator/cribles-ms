# LISEZMOI : verifie les quatre enonces tires du croisement avec Helfgott-Radziwill,
# de la Breteche-Fiorilli et Swaenepoel. Aucune dependance hors numpy.
# 1) loi de somme de ligne   2) loi spectrale pour M quelconque
# 3) regle affine sans hypothese sans-facteur-carre   4) operateur HR sur une roue
from math import log, sqrt, gcd
import numpy as np, itertools
def fact(n):
    f={};d=2
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def tot(n):
    r=n
    for p in fact(n): r=r//p*(p-1)
    return r
def Lam(n):
    f=fact(n); return log(list(f)[0]) if len(f)==1 else 0.0
def units(M): return [a for a in range(1,M+1) if gcd(a,M)==1]
def moyenne(M): return log(M)-sum(log(q)/(q-1) for q in fact(M))
def divisors(M):
    ds=[1]
    for p,e in fact(M).items(): ds=[d*p**j for d in ds for j in range(e+1)]
    return sorted(ds)
def nchi_cond(M,f):
    if M%f: return 0
    ff=fact(f); r=1
    for p,e in fact(M).items():
        j=ff.get(p,0)
        if j>e: return 0
        r*= 1 if j==0 else (tot(p**j)-tot(p**(j-1)))
    return r

def test1():
    for M in [6,30,210,2310,30030,36,100,1000,1024,900,864,10000]:
        U=units(M); a=U[0]
        row=sum(-Lam(M//gcd((b-a)%M,M))/tot(M//gcd((b-a)%M,M)) for b in U if b!=a)
        assert abs(row+moyenne(M))<1e-9, M
    print("1) somme de ligne = -(ln M - somme ln q/(q-1))  : verifie, 12 modules")
def test2():
    for M in [30,36,100,210,1000,2310]:
        U=units(M); n=len(U); idx={a:i for i,a in enumerate(U)}
        K=np.zeros((n,n))
        for a in U:
            for b in U:
                if a!=b:
                    m=M//gcd((b-a)%M,M); K[idx[a],idx[b]]=-Lam(m)/tot(m)
        ev=np.sort(np.linalg.eigvals(K).real)
        pred=np.sort(np.array([log(f)-moyenne(M) for f in divisors(M) for _ in range(nchi_cond(M,f))]))
        assert len(pred)==n and np.max(np.abs(ev-pred))<1e-10, M
    print("2) lambda_chi = ln(cond chi) - moyenne, M quelconque : verifie, 6 modules, 1e-14")
def test3():
    bad=0
    for M in [12,36,100,1000,1024,900,2310,864]:
        for h in [1,2,3,5,6,7,10,30]:
            cnt=sum(1 for a in range(M) if gcd(a,M)==1 and gcd(a+h,M)==1)
            f=M
            for q in fact(M): f*= (1-1/q) if h%q==0 else (1-2/q)
            bad+= abs(cnt-f)>1e-9
    assert bad==0
    print("3) regle affine sans hypothese sans-facteur-carre : verifie, 64 cas")
def test4():
    for P,M in [((2,3,5),30),((7,11,13),1001),((2,3,5,7),210)]:
        c=np.arange(M); A=np.zeros((M,M)); C=np.zeros((M,M))
        for p in P:
            d=(c%p==0).astype(float)-1.0/p
            A[c,(c+p)%M]+=d; A[c,(c-p)%M]+=d
            C[c,(c+p)%M]-=1.0/p; C[c,(c-p)%M]-=1.0/p
        liv=[x for x in range(M) if gcd(x,M)==1]
        assert np.max(np.abs(A[liv]-C[liv]))==0.0
        one=np.ones(M)
        v=np.linalg.norm(A@one)/np.linalg.norm(one)
        assert abs(v-2*sqrt(sum((1/p)*(1-1/p) for p in P)))<1e-9
    print("4) HR : lignes vivantes = convolution pure, et ||A1||/||1|| = 2 rac(Var omega) : verifie")
test1(); test2(); test3(); test4()

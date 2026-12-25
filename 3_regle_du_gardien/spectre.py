import numpy as np, math, itertools
def phi(m):
    r=m;n=m;p=2
    while p*p<=n:
        if n%p==0:
            r-=r//p
            while n%p==0: n//=p
        p+=1
    if n>1: r-=r//n
    return r
def Lam(m):
    n=m;p=2;f=[]
    while p*p<=n:
        if n%p==0:
            f.append(p)
            while n%p==0: n//=p
        p+=1
    if n>1: f.append(n)
    return math.log(f[0]) if len(f)==1 else 0.0
def units(N): return [a for a in range(1,N) if math.gcd(a,N)==1]
for N,Q in ((30,[2,3,5]),(210,[2,3,5,7]),(2310,[2,3,5,7,11])):
    U=units(N); k=len(U)
    K=np.zeros((k,k))
    for i,a in enumerate(U):
        for j,b in enumerate(U):
            if i!=j:
                m=N//math.gcd(b-a,N); K[i,j]=-Lam(m)/phi(m)
    ev=np.sort(np.linalg.eigvalsh(K))
    # prevision : ln(cond chi) - ln N + sum ln q/(q-1), chi parcourt les caracteres mod N
    C=-math.log(N)+sum(math.log(q)/(q-1) for q in Q)
    conds=[]
    for sub in itertools.chain.from_iterable(itertools.combinations(Q,r) for r in range(len(Q)+1)):
        c=1
        for q in sub: c*=q
        nb=1
        for q in sub: nb*=phi(q)-1 if False else (phi(q)-1)
        if 2 in sub: nb=0      # pas de caractere non trivial mod 2
        conds+= [math.log(c)+C]*max(nb,1 if not sub else nb)
    pred=np.sort(np.array(conds))
    print('N=%d  k=%d'%(N,k))
    print('  valeurs propres de K :', np.round(ev,4))
    print('  prevu ln(cond)+C     :', np.round(pred,4))
    print('  ecart max %.2e'%np.abs(ev-pred).max())
import numpy as np, math
from scipy.special import expi
COL=[1,7,11,13,17,19,23,29]; N=30
def phi(m):
    r=m;n=m;p=2
    while p*p<=n:
        if n%p==0:
            r-=r//p
            while n%p==0: n//=p
        p+=1
    if n>1: r-=r//n
    return r
def Lam(m):
    n=m;p=2;f=[]
    while p*p<=n:
        if n%p==0:
            f.append(p)
            while n%p==0: n//=p
        p+=1
    if n>1: f.append(n)
    return math.log(f[0]) if len(f)==1 else 0.0
K=np.zeros((8,8))
for i,a in enumerate(COL):
    for j,b in enumerate(COL):
        if i!=j:
            m=N//math.gcd(b-a,N); K[i,j]=-Lam(m)/phi(m)
w,V=np.linalg.eigh(K)
C0=-math.log(N)+sum(math.log(q)/(q-1) for q in (2,3,5))
cond=[round(math.exp(x-C0)) for x in w]
for f,H,A0 in (('c97.txt',9720,10**9),('c12.txt',9720,10**12)):
    A=np.loadtxt(f); nb=len(A)
    lo=A0+H*np.arange(nb); E=(expi(np.log(lo+H))-expi(np.log(lo)))/8.0
    D=A-E[:,None]; mu=E.mean(); x=float(lo.mean()); L=math.log(x)
    S=np.cov(D.T)/mu                       # covariance normalisee par la moyenne
    P=V.T@S@V                               # dans la base des caracteres
    d=np.diag(P); hors=P-np.diag(d)
    base=d.mean()-np.mean(w)/L
    print('x ~ %.0e   ln x = %.2f   base (diagonale) %.4f'%(x,L,base))
    print('  cond(chi)   valeur propre mesuree    prevue base + ln(cond)/ln x    ecart')
    for i in range(8):
        print('     %2d          %+.5f                %+.5f              %+.1e'%(cond[i],d[i],base+w[i]/L,d[i]-base-w[i]/L))
    print('  hors-diagonale max %.2e  (bruit ~ %.2e)'%(np.abs(hors).max(),d.mean()*math.sqrt(2/nb)))

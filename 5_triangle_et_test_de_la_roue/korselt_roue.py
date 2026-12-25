# Structure d'un composé accepté par la roue à r rayons, pour toute roue r.
# 1) Lenstra généralisé (local) : si d = ordre de p modulo r est pair et n ≡ p^i (mod 2r(p^(d/2) − 1)), alors
#    (x − 1)^n = x^n − 1 modulo (p, x^r − 1).
# 2) Critère de type Korselt : pour n ≡ p^i (mod r), l'identité modulo p équivaut à  o_p | n − p^i,
#    où o_p est l'ordre de x − 1 dans (F_p[x]/Φ_r)*.
# 3) Sous-corps quadratique : un n accepté vérifie V_n(a_r, r) ≡ a_r et U_n(a_r, r) ≡ (n/r)  (mod p).
import random, sys, itertools, cmath, math
def isprime(m):
    if m<2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if m%q==0: return m==q
    d=m-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,m)
        if x in (1,m-1): continue
        for _ in range(s-1):
            x=x*x%m
            if x==m-1: break
        else: return False
    return True
def mul(a,b,r,m):
    c=[0]*r
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: c[(i+j)%r]=(c[(i+j)%r]+x*y)%m
    return c
def pw(base,e,r,m):
    res=[0]*r; res[0]=1%m
    while e:
        if e&1: res=mul(res,base,r,m)
        base=mul(base,base,r,m); e>>=1
    return res
def passe(n,r,m):          # (x-1)^n == x^n - 1 modulo (m, x^r - 1)
    u=[0]*r; u[0]=(m-1)%m; u[1]=1
    t=[0]*r; t[0]=(m-1)%m; t[n%r]=(t[n%r]+1)%m
    return pw(u,n,r,m)==t
def a_r(r):                # trace de alpha = produit des (1 - zeta^k), k résidu quadratique
    z=cmath.exp(2j*cmath.pi/r); QR={k*k%r for k in range(1,r)}
    A=1; B=1
    for k in range(1,r):
        if k in QR: A*=1-z**k
        else: B*=1-z**k
    return round((A+B).real), round((A*B).real)
def lucas(P,Q,n,m):        # (U_n, V_n) modulo m
    def mm(X,Y): return [[sum(X[i][k]*Y[k][j] for k in range(2))%m for j in range(2)] for i in range(2)]
    M=[[P%m,(-Q)%m],[1,0]]; R=[[1,0],[0,1]]; e=n
    while e:
        if e&1: R=mm(R,M)
        M=mm(M,M); e>>=1
    U=R[1][0]; V=(2*R[0][0]-P*R[1][0])%m
    return U,V
random.seed(1)
print('a_r, r :',[(r,)+a_r(r) for r in (3,5,7,11,13,17,19,23,29,31)])
# 1) Lenstra généralisé, local
tot=0; bad=0
for r in (5,7,11,13,17):
    for p in [q for q in range(3,400) if isprime(q) and q!=r]:
        d=next(k for k in range(1,r) if pow(p,k,r)==1)
        if d%2: continue
        M=2*r*(p**(d//2)-1)
        for _ in range(6):
            i=random.randrange(d); n=pow(p,i,M)+M*random.randrange(1,50)
            tot+=1
            if not passe(n,r,p): bad+=1
print('1) Lenstra généralisé : couples testés',tot,' échecs',bad)
# 3) conséquence quadratique, locale : tous les (n, p) où l'identité tient modulo p
tot=0; bad=0; nontriv=0
for r in (3,5,7,11,13):
    P,Q=a_r(r); D=P*P-4*Q
    for p in [q for q in range(3,300) if isprime(q) and q!=r and D%q]:
        for n in range(3,4000,2):
            if n%r==0: continue
            if passe(n,r,p):
                tot+=1
                U,V=lucas(P,Q,n,p); leg=1 if pow(n,(r-1)//2,r)==1 else -1
                if V!=P%p or U!=leg%p: bad+=1
                if leg==-1: nontriv+=1
print('3) Lucas (a_r, r) : couples acceptés',tot,' dont (n/r) = -1 :',nontriv,' échecs',bad)

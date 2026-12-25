# Banc d'essai sur grands nombres (Python, entiers natifs) : Miller–Rabin (1 base), BPSW,
# test de la roue naïf (produits de coefficients) et test de la roue par substitution de Kronecker.
import random, time, sys
def sprp(n,a):
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    x=pow(a,d,n)
    if x in (1,n-1): return True
    for _ in range(s-1):
        x=x*x%n
        if x==n-1: return True
    return False
def jacobi(a,n):
    a%=n; s=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5): s=-s
        a,n=n,a
        if a%4==3 and n%4==3: s=-s
        a%=n
    return s if n==1 else 0
def lucas(n):
    D=5
    while jacobi(D,n)!=-1: D= -(D+2) if D>0 else -D+2
    P,Q=1,(1-D)//4
    d=n+1; s=0
    while d%2==0: d//=2; s+=1
    U,V,Qk=1,P,Q%n
    inv2=(n+1)//2
    for b in bin(d)[3:]:
        U=U*V%n; V=(V*V-2*Qk)%n; Qk=Qk*Qk%n
        if b=='1':
            U,V=(P*U+V)*inv2%n,(D*U+P*V)*inv2%n; Qk=Qk*Q%n
    if U==0 or V==0: return True
    for _ in range(s-1):
        V=(V*V-2*Qk)%n; Qk=Qk*Qk%n
        if V==0: return True
    return False
def bpsw(n): return sprp(n,2) and lucas(n)
def choixr(n):
    for r in (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
        if n%r and (n*n)%r!=1: return r
def roue_naif(n):
    r=choixr(n)
    def sq(a):
        c=[0]*r
        for i in range(r):
            if a[i]:
                for j in range(r): c[(i+j)%r]+=a[i]*a[j]
        return [x%n for x in c]
    a=[0]*r; a[0]=1
    for b in bin(n)[2:]:
        a=sq(a)
        if b=='1': a=[(a[k-1]-a[k])%n for k in range(r)]
    w=[0]*r; w[n%r]=1; w[0]=(w[0]-1)%n
    return a==w
def roue_kron(n):
    # carré d'un polynôme par un seul produit d'entiers (substitution de Kronecker), puis repli modulo x^r - 1
    r=choixr(n); B=2*n.bit_length()+r.bit_length()+1; M=(1<<B)-1
    a=[0]*r; a[0]=1
    for b in bin(n)[2:]:
        A=0
        for c in reversed(a): A=(A<<B)|c
        C=A*A
        t=[0]*r
        for k in range(2*r-1): t[k%r]+=(C>>(B*k))&M
        a=[x%n for x in t]
        if b=='1': a=[(a[k-1]-a[k])%n for k in range(r)]
    w=[0]*r; w[n%r]=1; w[0]=(w[0]-1)%n
    return a==w
def premier_aleatoire(bits,rng):
    while True:
        n=rng.getrandbits(bits)|(1<<(bits-1))|1
        if all(n%p for p in (3,5,7,11,13)) and sprp(n,2) and sprp(n,3) and lucas(n): return n
rng=random.Random(1)
for bits in [int(x) for x in sys.argv[1].split(',')]:
    ns=[premier_aleatoire(bits,rng) for _ in range(int(sys.argv[2]))]
    res={}
    for nom,f in (("Miller–Rabin, 1 base",lambda n:sprp(n,2)),("BPSW",bpsw),("roue naïve",roue_naif),("roue Kronecker",roue_kron)):
        if nom=="roue naïve" and bits>4096: continue
        t=time.perf_counter(); ok=all(f(n) for n in ns); dt=(time.perf_counter()-t)/len(ns)*1e3
        res[nom]=dt; print(f"{bits:5d} bits  {nom:22s} {dt:10.2f} ms  {'ok' if ok else 'ERREUR'}",flush=True)
    rs=[choixr(n) for n in ns]; print(f"      r moyen {sum(rs)/len(rs):.1f} ; roue Kronecker / MR = {res['roue Kronecker']/res['Miller–Rabin, 1 base']:.1f}",flush=True)

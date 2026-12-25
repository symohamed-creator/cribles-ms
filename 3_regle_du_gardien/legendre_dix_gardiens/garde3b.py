# Facteur du gardien 3, par l'identité de trilinéarité : A(2q) = (1/2) Σ_{(d1,d2) mod 3} n(d1,d2) A_6q(d1,d2)
# (la roue 2q ne se calcule pas directement : le facteur local en 3 des séries à trois termes s'annule).
# usage : python3 garde3b.py m q1,q2,...   (à lancer depuis pistes5)
import sys, math
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
m=int(sys.argv[1]); p=3
for q in [int(x) for x in sys.argv[2].split(',')]:
    N=6*q
    psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
    J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
    P=sorted((J(u,v),u,v) for u in range(1,q) for v in range(u+1,q)); choix=[P[0],P[1],P[-1],P[-2]]
    def crt(d,u):
        for c in range(0,N,2):
            if c%3==d%3 and c%q==u%q: return c
    res={}
    for d1 in range(3):
        for d2 in range(3):
            n=sum(1 for i in range(3) if i%3 and (i+d1)%3 and (i+d2)%3)
            if n==0: continue
            ks=[runf(N,crt(d1,u),crt(d2,v),N*m)[0] for j,u,v in choix]
            A=((ks[2]+ks[3])-(ks[0]+ks[1]))/2/(choix[2][0]-choix[0][0])
            res[(d1,d2)]=(A,n)
    A2=sum(n*A for A,n in res.values())/(p-1); A6=res[(0,0)][0]
    L1=-sum(psi(a)*math.log(math.sin(math.pi*a/q)) for a in range(1,q))/math.sqrt(q); u=L1/q**1.5
    print(f"q={q} (2/q)={psi(2):+d} (3/q)={psi(3):+d}  A(2q)={A2:+.6f} ({A2/u:+.3f} u)  A(6q)={A6:+.6f} ({A6/u:+.3f} u)  facteur du 3 = {A6/A2:+.4f}",flush=True)

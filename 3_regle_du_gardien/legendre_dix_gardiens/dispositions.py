# Identité exacte (trilinéarité du cumulant) : A_N = (1/(p−1)) Σ_{(d1,d2) mod p} n(d1,d2) A_pN(d1,d2),
# n = nombre de i mod p tels que i, i+d1, i+d2 soient non nuls. On mesure A_pN(d1,d2) pour chaque disposition modulo p.
import sys
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
q=int(sys.argv[1]); p=int(sys.argv[2]); M=6; N=M*p*q; m=int(sys.argv[3])
psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
P=sorted((J(u,v),u,v) for u in range(1,q) for v in range(u+1,q))
choix=[P[0],P[1],P[-1],P[-2]]
def crt(d,u):   # c ≡ 0 (6), c ≡ d (p), c ≡ u (q)
    for c in range(0,N,6):
        if c%p==d%p and c%q==u%q: return c
res={}
for d1 in range(p):
    for d2 in range(p):
        ks=[(j,runf(N,crt(d1,u),crt(d2,v),N*m)[0]) for j,u,v in choix]
        lo=(ks[0][1]+ks[1][1])/2; hi=(ks[2][1]+ks[3][1])/2
        A=(hi-lo)/(choix[2][0]-choix[0][0]); base=(hi+lo)/2
        n=sum(1 for i in range(p) if i%p and (i+d1)%p and (i+d2)%p)
        res[(d1,d2)]=(A,base,n); print(d1,d2,n,f"A={A:.6f} base={base:.5f}",flush=True)
AN=sum(n*A for A,b,n in res.values())/(p-1); BN=sum(n*b for A,b,n in res.values())/(p-1)
print(f"identité : A_N reconstruit = {AN:.6f} ; base reconstruite = {BN:.5f} ; facteur A_pN(0,0)/A_N = {res[(0,0)][0]/AN:.4f}")

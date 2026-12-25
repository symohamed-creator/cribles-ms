# Deux gardiens à la fois (q = 5) : le facteur de la roue 30·p1·p2 est-il le produit des deux facteurs ?
import sys
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
q=5; m=int(sys.argv[1])
psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
P=sorted((J(u,v),u,v) for u in range(1,q) for v in range(u+1,q)); lo,hi=P[0],P[-1]
def ampl(M):
    N=M*q; k=[runf(N,M*a%N,M*b%N,N*m)[0] for _,a,b in (lo,hi)]; return (k[1]-k[0])/(hi[0]-lo[0])
A0=ampl(6)
for p1,p2 in [(7,11),(7,13)]:
    A=ampl(6*p1*p2); print(f"roue 30·{p1}·{p2} : facteur {A/A0:.4f}",flush=True)

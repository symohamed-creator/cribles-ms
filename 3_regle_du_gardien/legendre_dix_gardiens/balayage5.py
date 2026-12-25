# q = 5 : facteur f(p) = A(roue 30p) / A(roue 30), pour une liste de gardiens p. Deux orbites (J = −2 et +2).
import sys
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
q=5; m=int(sys.argv[1]); ps=[int(x) for x in sys.argv[2].split(',')]
psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
def ampl(M):
    N=M*q; P=sorted((J(u,v),u,v) for u in range(1,q) for v in range(u+1,q)); lo,hi=P[0],P[-1]
    k=[runf(N,M*a%N,M*b%N,N*m)[0] for _,a,b in (lo,hi)]
    return (k[1]-k[0])/(hi[0]-lo[0])
A0=ampl(6); print(f"A(30) = {A0:.6f}",flush=True)
for p in ps:
    A=ampl(6*p); print(f"p={p:3d} (p/5)={psi(p):+d}  A={A:.6f}  facteur={A/A0:+.4f}",flush=True)

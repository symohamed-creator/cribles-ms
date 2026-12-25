# Amplitude A du terme en J dans une roue N = M·q quelconque (6 | M) : deux triplets, J maximal et J minimal.
# A = (kappa(J max) − kappa(J min)) / (J max − J min). Suppose la loi exacte ; sert à lire l'effet d'un gardien ajouté.
import sys
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
q=int(sys.argv[1]); M=int(sys.argv[2]); N=M*q; m=int(sys.argv[3]) if len(sys.argv)>3 else 100000
def psi(a): a%=q; return 0 if a==0 else (1 if pow(a,(q-1)//2,q)==1 else -1)
def J(u,v): return sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
P=sorted((J(M*u,M*v),u,v) for u in range(1,q) for v in range(u+1,q))
lo,hi=P[0],P[-1]
klo=runf(N,M*lo[1],M*lo[2],N*m)[0]; khi=runf(N,M*hi[1],M*hi[2],N*m)[0]
print(f"q={q} M={M} N={N} J={lo[0]},{hi[0]} kappa={klo:.5f},{khi:.5f} A={(khi-klo)/(hi[0]-lo[0]):.6f}",flush=True)

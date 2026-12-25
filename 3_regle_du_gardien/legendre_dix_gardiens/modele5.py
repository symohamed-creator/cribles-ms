# Le facteur du gardien p dans le modèle de Hardy–Littlewood (séries singulières exactes, sans premiers).
# q = 5, roue 30p contre roue 30, M tours ; même définition que balayage5.py.   usage : python3 modele5.py M p1,p2,...
import sys,subprocess
from consts import consts_str
q=5; Mt=int(sys.argv[1]); ps=[int(x) for x in sys.argv[2].split(',')]
psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
def phi(n):
    r=n;m=n;d=2
    while d*d<=m:
        if m%d==0:
            r-=r//d
            while m%d==0:m//=d
        d+=1
    return r-r//m if m>1 else r
def ampl(K):
    N=K*q; C2,C3=consts_str(N); rho=N/phi(N)
    P=sorted((J(u,v),u,v) for u in range(1,q) for v in range(u+1,q)); lo,hi=P[0],P[-1]
    G=[]
    for _,u,v in (lo,hi):
        d=sorted((K*u%N,K*v%N))
        G.append(rho*rho*float(subprocess.run(['./tripa',str(N),str(d[0]),str(d[1]),C2,C3,str(Mt)],capture_output=True,text=True).stdout.split()[1]))
    return (G[1]-G[0])/(hi[0]-lo[0])
A0=ampl(6); print('modele M=%d  A(30)=%.6f'%(Mt,A0),flush=True)
for p in ps:
    A=ampl(6*p); print('p=%3d (p/5)=%+d  facteur modele %+.4f'%(p,psi(p),A/A0),flush=True)

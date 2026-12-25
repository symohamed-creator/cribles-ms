# Ce qui reste après le terme en J : test de fonctions des trois écarts modulo q.
import sys, re, math, numpy as np
f=sys.argv[1]; q=int(sys.argv[2])
D=[(int(m[1]),int(m[2]),int(m[4]),float(m[5])) for l in open(f) for m in [re.match(r"\((\d+), (\d+)\) (-?\d+) (\d+) (-?[\d.]+)",l)] if m]
psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
ls=lambda x: math.log(abs(2*math.sin(math.pi*x/q)))
y=np.array([d[3] for d in D]); w=np.array([d[2] for d in D],float); W=np.sqrt(w)
def fit(feats,nom):
    X=np.array([[1.0]+[g(c1%q,c2%q) for g in feats] for c1,c2,_,_ in D])
    c,*_=np.linalg.lstsq(X*W[:,None],y*W,rcond=None); r=y-X@c; ym=(w*y).sum()/w.sum()
    print(f"{nom:52s} R² = {1-(w*r*r).sum()/(w*(y-ym)**2).sum():.4f}  résidu max {abs(r).max():.5f}  coefficients {np.round(c,6)}")
    return r
Jf=lambda u,v:J(u,v)
fit([Jf],"J")
fit([Jf,lambda u,v:ls(u)+ls(v)+ls(v-u)],"J + Σ ln|2 sin(πd/q)| sur les trois écarts")
fit([Jf,lambda u,v:ls(u)+ls(v)+ls(v-u),lambda u,v:ls(u)**2+ls(v)**2+ls(v-u)**2],"J + log-sinus + carrés")
fit([Jf,lambda u,v:psi(u)+psi(v)+psi(v-u)],"J + Σ ψ(écart)")
fit([Jf,lambda u,v:psi(u*v*(v-u))],"J + ψ(produit des écarts)")
fit([Jf,lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v)*ls(s) for s in range(1,q))],"J + Σ ψψψ·ln|2 sin(πs/q)|")
fit([Jf,lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v)*ls(s) for s in range(1,q)),lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v)*(ls(s+u)+ls(s+v)) for s in range(q) if (s+u)%q and (s+v)%q)],"J + Σ ψψψ·(log-sinus des trois distances au point s)")

# Modèle du quatrième point modulo p : T(r1,r2,r3) = Σ_s g(s−r1)g(s−r2)g(s−r3), avec g pair = a·δ0 + b + c·ψ_p.
# Ajusté sur les 25 amplitudes mesurées (disp13_5.txt). Trois paramètres pour 25 valeurs (5 classes).
import re, numpy as np
from scipy.optimize import least_squares
p=5
L=[l.split() for l in open('disp13_5.txt') if re.match(r"^\d \d ",l)]
D={(int(a),int(b)):float(c.split('=')[1]) for a,b,_,c,_ in L}
psi=lambda x:0 if x%p==0 else (1 if pow(x%p,(p-1)//2,p)==1 else -1)
def T(prm,d1,d2):
    a,b,c=prm; g=lambda x:(a if x%p==0 else 0)+b+c*psi(x)
    return sum(g(s)*g(s-d1)*g(s-d2) for s in range(p))
keys=sorted(D); y=np.array([D[k] for k in keys])
best=None
for x0 in np.random.default_rng(0).normal(size=(200,3))*0.2:
    r=least_squares(lambda prm:np.array([T(prm,*k) for k in keys])-y,x0)
    if best is None or r.cost<best.cost: best=r
pred=np.array([T(best.x,*k) for k in keys]); res=y-pred
print("g = a·δ0 + b + c·ψ5 :",np.round(best.x,4)," résidu max",round(abs(res).max(),5)," écart-type du résidu",round(res.std(),5)," R² =",round(1-(res**2).sum()/((y-y.mean())**2).sum(),4))
for k in [(0,0),(0,1),(0,2),(1,2),(1,3)]: print("  ",k,"mesuré",round(D[k],5),"modèle",round(T(best.x,*k),5))
a,b,c=best.x; print("  g(0) =",round(a+b,4),"  g(carré) =",round(b+c,4),"  g(non carré) =",round(b-c,4))

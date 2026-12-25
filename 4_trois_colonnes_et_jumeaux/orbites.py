# Moyenne de kappa* sur toutes les paires (c1,c2) d'un crible N = 6q, trois colonnes cousines par q.
# Comparee a (3/2) (ln q/(q-1))^2.
import itertools,sys,json
from math import log
from runf import runf
q=int(sys.argv[1]); N=6*q; m=int(sys.argv[2]) if len(sys.argv)>2 else 100000
def key(c1,c2):
    pts=(0,c1,c2); ks=[]
    for x,y,z in itertools.permutations(pts):
        for s in (1,-1): ks.append(((s*(y-x))%N,(s*(z-x))%N))
    return min(ks)
vals={};tot=0;n=0
for u in range(1,q):
    for v in range(1,q):
        if u==v: continue
        k=key(6*u,6*v)
        if k not in vals:
            vals[k]=runf(N,k[0],k[1],N*m)[0]; print(k,(k[0]//6%q,k[1]//6%q),round(vals[k],4),flush=True)
        tot+=vals[k];n+=1
print("q=%d  moyenne sur %d paires : %.4f   (3/2)lambda^2 = %.4f"%(q,n,tot/n,1.5*(log(q)/(q-1))**2))
json.dump({str(k):v for k,v in vals.items()},open('orb_%d.json'%q,'w'))

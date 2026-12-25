# kappa* asymptotique (somme gaussienne, H = 3e6 et 9e6) pour les 56 triplets de colonnes du MS-30
import itertools,json
from runf import runf
cls=[1,7,11,13,17,19,23,29]; out={}; seen={}
def key(a,b,c):
    # invariants : differences a symetrie pres (S3 et signe)
    ks=[]
    for x,y,z in itertools.permutations((a,b,c)):
        for s in (1,-1):
            ks.append(((s*(y-x))%30,(s*(z-x))%30))
    return min(ks)
for a,b,c in itertools.combinations(cls,3):
    k=key(a,b,c)
    if k not in seen:
        seen[k]=[round(runf(30,k[0],k[1],H)[0],4) for H in (3*10**6,9*10**6)]
        print(k,seen[k],flush=True)
    out["%d %d %d"%(a,b,c)]=(k,seen[k])
json.dump(out,open('asym30.json','w'))

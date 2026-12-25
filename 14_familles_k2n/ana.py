import math
def ispow(k):
    for j in range(2,14):
        r=round(k**(1/j))
        for c in (r-1,r,r+1):
            if c>1 and c**j==k: return True
    return False
res={}
for s,f in (('+','plus.txt'),('-','moins.txt')):
    rows=[tuple(map(float,l.split())) for l in open(f)]
    rows=[r for r in rows if not ispow(int(r[0]))]
    P=sum(r[2] for r in rows); O=sum(r[3] for r in rows)
    rows.sort(key=lambda r:r[1])
    n=len(rows); bins=[]
    for b in range(10):
        part=rows[b*n//10:(b+1)*n//10]
        bins.append((sum(r[1] for r in part)/len(part), sum(r[2] for r in part), sum(r[3] for r in part), len(part)))
    meanC=sum(r[1] for r in rows)/n
    zero=[int(r[0]) for r in rows if r[3]==0]
    # chi2 par k
    chi=sum((r[3]-r[2])**2/r[2] for r in rows if r[2]>0)/n
    res[s]=(n,P,O,meanC,bins,zero,chi)
    print(s,"k:",n,"prevu %.0f observe %.0f rapport %.4f  C moyen %.4f  chi2/k %.3f"%(P,O,O/P,meanC,chi))
    for b in bins: print("   C~%.3f prevu %.0f obs %.0f (%d k) ratio %.3f"%(b[0],b[1],b[2],b[3],b[2]/b[1]))
    print("  k sans premier n<=1500:",len(zero),zero[:20])
import json; json.dump(res,open('ana.json','w'))

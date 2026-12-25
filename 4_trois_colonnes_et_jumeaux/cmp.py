import json,numpy as np
P=json.load(open('pred30_300.json'))
def load(f):
    C={};T={}
    for l in open(f):
        w=l.split()
        if w[0]=='C': C[' '.join(w[1:3])]=(float(w[3]),float(w[4]))
        if w[0]=='T': T[' '.join(w[1:4])]=(float(w[4]),float(w[5]))
    return C,T
Ca,Ta=load('c3a.txt');Cb,Tb=load('c3b.txt')
def comb(a,b): return ((a[0]+b[0])/2,(a[1]**2+b[1]**2)**.5/2)
C={k:comb(Ca[k],Cb[k]) for k in Ca};T={k:comb(Ta[k],Tb[k]) for k in Ta}
x=np.array([P['C'][k] for k in C]);y=np.array([C[k][0] for k in C]);e=np.array([C[k][1] for k in C])
print('paires: corr',np.corrcoef(x,y)[0,1],'pente',np.sum(x*y)/np.sum(x*x),'chi2/n',np.mean(((y-x)/e)**2))
x=np.array([P['T'][k] for k in T]);y=np.array([T[k][0] for k in T]);e=np.array([T[k][1] for k in T])
print('triplets: n',len(x),'corr',np.corrcoef(x,y)[0,1],'pente',np.sum(x*y)/np.sum(x*x),'+-',np.mean(e)/np.sqrt(np.sum(x*x)),'chi2/n',np.mean(((y-x)/e)**2),'err moy',e.mean())
print('min/max prevu',x.min(),x.max())
# par valeurs prevues distinctes
from collections import defaultdict
g=defaultdict(list)
for k in T: g[round(P['T'][k],4)].append(T[k])
for v in sorted(g): 
    a=np.array(g[v]); print(v,len(a),round(a[:,0].mean(),4),'+-',round((a[:,1]**2).sum()**.5/len(a),4))
json.dump({'C':C,'T':T},open('mes30_300.json','w'))

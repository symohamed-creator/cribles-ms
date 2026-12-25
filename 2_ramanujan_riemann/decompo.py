import numpy as np, math, json
M=20_000_000
s=np.ones(M+1,bool); s[:2]=0
for p in range(2,int(M**.5)+1):
    if s[p]: s[p*p::p]=0
P=np.nonzero(s)[0].astype(np.float64)
lr=np.cumsum(np.log(P/(P-1))); th=np.cumsum(np.log(P)); eg=math.exp(0.5772156649015329)
c=(np.exp(lr)-eg*np.log(th))*np.sqrt(th)
A=eg*(np.log(P)-np.log(th))*np.sqrt(th)        # partie taille du crible / dernier gardien
B=(np.exp(lr)-eg*np.log(P))*np.sqrt(th)        # partie Mertens
X=eg*(P-th)/np.sqrt(P)                           # e^g (x - theta)/sqrt x
for k in [10,100,1000,10**4,10**5,10**6,len(P)]:
    i=k-1; print(k,int(P[i]),'c=%.4f A=%.4f B=%.4f  A/eg=%.3f B/eg=%.3f  (x-theta)/sqrtx=%.3f'%(c[i],A[i],B[i],A[i]/eg,B[i]/eg,(P[i]-th[i])/math.sqrt(P[i])))
m=P>1e5
print('moyennes p>1e5 : A/eg %.3f  B/eg %.3f'%(np.mean(A[m])/eg,np.mean(B[m])/eg))
print('theta<x partout jusqu a 2e7 :',bool(np.all(th<P)))
idx=np.unique(np.round(np.logspace(0,math.log10(len(P)-1),500)).astype(int))
json.dump({'k':(idx+1).tolist(),'c':c[idx].tolist(),'A':A[idx].tolist(),'B':B[idx].tolist()},open('decompo.json','w'))

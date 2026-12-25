import numpy as np
N=10**8; s=np.ones(N+1,bool); s[:2]=0
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=0
pr=np.nonzero(s)[0]; ps=pr[pr<=int(N**.5)]
c1=np.cumsum(s&(np.arange(N+1)%6==1)); c5=np.cumsum(s&(np.arange(N+1)%6==5))
mn=(9,None); fails=[]
for p,q in zip(ps[1:],ps[2:]):
    a=c1[q*q]-c1[p*p]; b=c5[q*q]-c5[p*p]
    if min(a,b)<mn[0]: mn=(min(a,b),(p,q,a,b))
    if min(a,b)<2: fails.append((p,q,a,b))
print('marches testées jusqu a',ps[-1],'min',mn,'échecs',fails[:5])
# minimum relatif aux marches courtes
import math
r=[(min(c1[q*q]-c1[p*p],c5[q*q]-c5[p*p]),p,q) for p,q in zip(ps[1:],ps[2:]) if p>1000]
print('plus petit min pour p>1000:',min(r))

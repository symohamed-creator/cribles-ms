import numpy as np, math, json
Z=np.loadtxt('zeros.txt'); Z[:5]=[14.134725142,21.022039639,25.010857580,30.424876126,32.935061588]
M=20_000_000
s=np.ones(M+1,bool); s[:2]=0
for p in range(2,int(M**.5)+1):
    if s[p]: s[p*p::p]=0
P=np.nonzero(s)[0].astype(np.float64)
lr=np.cumsum(np.log(P/(P-1))); th=np.cumsum(np.log(P)); eg=math.exp(0.5772156649015329)
c=(np.exp(lr)-eg*np.log(th))*np.sqrt(th)
idx=np.unique(np.round(np.logspace(1,math.log10(len(P)-1),400)).astype(int))
x=P[idx]
w=1/(0.25+Z**2)
W=np.array([2*np.sum(w*np.cos(Z*math.log(xx))) for xx in x])
beta=2+0.5772156649-math.log(math.pi)-2*math.log(2)
pred=eg*(2+W)
for sg in (1,-1):
    pr=eg*(2+sg*W); print('signe',sg,'ecart moyen', np.mean(np.abs(c[idx]-pr)), 'ecart k>1e4', np.mean(np.abs(c[idx][idx>1e4]-pr[idx>1e4])))
print('beta',beta, 'somme tronquee', 2*w.sum())
json.dump({'k':(idx+1).tolist(),'p':x.tolist(),'c':c[idx].tolist(),'W':W.tolist(),'beta':beta},open('nicw.json','w'))
for i in [0,100,200,300,399]: print(int(idx[i]+1),int(x[i]),round(c[idx][i],4),round(eg*(2+W[i]),4),round(eg*(2-W[i]),4))

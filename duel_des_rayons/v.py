import numpy as np
D=np.loadtxt('m.txt',dtype=np.int64)
p,q,c=D[:,0],D[:,1],D[:,2:]
cols=np.array([a for a in range(1,210) if a%2 and a%3 and a%5 and a%7]); sig=np.where(cols%6==1,1,-1)
A=(c*sig).sum(1).astype(float); C=c.sum(1)
m=(q*q-p*p)//24; L=4*m
X=((p*p+q*q)/2).astype(float); lX=np.log(X)
C2=0.6601618158468696
for S4 in [2*C2]:
  Q=-0.5*L*np.log(L)+0.266204*L
  pred=6*L/lX-12*S4*L/lX**2+12*Q/lX**2
  for k0 in [0,1000,3000]:
    s=slice(k0,None)
    print(k0,'ratio Var mesurée/prévue',((A[s]-A[s].mean())**2).sum()/pred[s].sum(), ' A2 brut',(A[s]**2).sum()/pred[s].sum())
Qf=lambda L:-0.5*L*np.log(L)+0.266204*L
L1,L2=L[:-1].astype(float),L[1:].astype(float); lx=np.log(X[:-1]*1.0)
pc=6*(Qf(L1+L2)-Qf(L1)-Qf(L2))/lx**2
Ac=A-A.mean()
print('cov mesurée/prévue',(Ac[:-1]*Ac[1:]).sum()/pc.sum())
print('corr prévue moyenne',(pc/np.sqrt(pred[:-1]*pred[1:])).mean())
pr=Ac[:-1]*Ac[1:]; n=len(pr)
print('erreur relative', pr.std()*np.sqrt(n)/pc.sum())
ok=(pred[:-1]>0)&(pred[1:]>0)
print('corr prévue moyenne',(pc[ok]/np.sqrt(pred[:-1][ok]*pred[1:][ok])).mean(), 'neg pred',(~ok).sum())
# check sign of first: early marches
print(pred[:5], L[:5])

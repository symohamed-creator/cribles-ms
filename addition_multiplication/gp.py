import numpy as np
M=2_000_000
s=np.ones(M+1,bool); s[:2]=False
for i in range(2,int(M**.5)+1):
    if s[i]: s[i*i::i]=False
n=np.arange(M+1)
G=[1,7,11,13,17,19,23,29]
B=600
H={a:np.bincount((n[s&(n%30==a)&(n>5)])//B,minlength=M//B+2).astype(float) for a in G}
pr=np.nonzero(s)[0]; pr=pr[pr>5]
meas={a:0 for a in G}; pred={a:0.0 for a in G}
for N in range(1_200_000,1_999_000,B):
    p=pr[pr<N]; q=N-p; ok=s[q]&(q>5)
    K=N//B
    for a in G:
        b=(30-a)%30
        meas[a]+=int(((p%30==a)&ok).sum())
        ha=H[a][:K]; hb=H[b][:K][::-1]   # bin i pairs with bin K-1-i
        hb2=H[b][1:K+1][::-1]
        pred[a]+=0.5*(ha*hb).sum()+0.5*(ha*hb2).sum()
Tm=sum(meas.values()); Tp=sum(pred.values())
for a in G: print(a, round(meas[a]/Tm*8,4), round(pred[a]/Tp*8,4))

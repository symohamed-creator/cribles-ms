import numpy as np, sys
X=2_000_000
s=np.ones(X+1,bool); s[:2]=False
for i in range(2,int(X**.5)+1):
    if s[i]: s[i*i::i]=False
n=np.arange(X+1)
def energy(A):
    f=np.fft.rfft(A,2*len(A)); r=np.rint(np.fft.irfft(f*f)); return (r**2).sum()
rng=np.random.default_rng(5)
for a in [7,11,13,17,19,23,29]:
    A=(s&(n%30==a)); cand=np.nonzero((n%30==a)&(n>1))[0]; Ep=energy(A.astype(float))
    cnt=np.add.reduceat(A[cand].astype(int),np.arange(0,len(cand),100))
    Es=[]
    for t in range(2):
        B=np.zeros(X+1)
        for k,i in zip(cnt,range(0,len(cand),100)):
            c=cand[i:i+100]; B[rng.choice(c,k,replace=False)]=1
        Es.append(energy(B))
    print(a, round(Ep/np.mean(Es),4), flush=True)

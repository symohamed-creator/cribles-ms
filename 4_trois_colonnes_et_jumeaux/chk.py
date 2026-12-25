import numpy as np, math
H=99999990; N=30; c=6; L=H+4
spf=np.zeros(L+1,dtype=np.int32)
for i in range(2,int(L**.5)+1):
    if spf[i]==0:
        idx=np.arange(i*i,L+1,i); m=spf[idx]==0; spf[idx[m]]=i
r=np.arange(L+1); spf[(spf==0)&(r>=2)]=r[(spf==0)&(r>=2)]
M=2*10**7; s=np.ones(M+1,bool); s[:2]=0
for i in range(2,int(M**.5)+1):
    if s[i]: s[i*i::i]=0
P=np.nonzero(s)[0]; P=P[N%P!=0].astype(float); C=math.exp(np.sum(np.log1p(-4/P)-2*np.log1p(-2/P)))
def primes(y):
    out=set()
    while y>1:
        p=int(spf[y]); out.add(p)
        while y%p==0: y//=p
    return out
tot=0.0
for x in range(1,H):
    if x%N not in (c,N-c): continue
    ps=set()
    for y in (x,x-2,x+2):
        if y>0: ps|=primes(y)
    R=C
    for p in ps:
        if N%p==0: continue
        nu=2 if x%p==0 else (3 if (x-2)%p==0 or (x+2)%p==0 else 4)
        R*=(1-nu/p)/(1-4/p)
    tot+=(H-x)*(R-1)
print(H, tot/H)

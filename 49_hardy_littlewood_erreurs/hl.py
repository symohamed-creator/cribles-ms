import numpy as np, math
Y=10**8; D=400
N=Y+D+1
s=np.ones(N+1,dtype=bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
lam=np.zeros(N+1); idx=np.nonzero(s)[0]; idx=idx[idx>3]
lam[idx]=np.log(idx)
# Λ0 sur premiers seulement (puissances negligeables pour l'illustration), centre
l0=lam-1.0; l0[:5]=0
chi=np.zeros(N+1); chi[idx[idx%6==1]]=1; chi[idx[idx%6==5]]=-1
l1=lam*chi
C2=0.66016181584686957
def S(d):
    if d%2: return 0.0
    s_=2*C2; m=d
    while m%2==0: m//=2
    for p in range(3,int(d**.5)+2):
        if m%p==0:
            s_*=(p-1)/(p-2)
            while m%p==0: m//=p
    if m>2: s_*=(m-1)/(m-2)
    return s_
E0=[];E1=[]
a0=l0[1:Y+1]; a1=l1[1:Y+1]
for d in range(1,D+1):
    v0=float(np.dot(a0,l0[1+d:Y+1+d])); v1=float(np.dot(a1,l1[1+d:Y+1+d]))
    sd=S(d); s1=sd*(1 if d%6==0 else (-1 if d%2==0 else 0))
    E0.append((v0-(sd-1)*Y)/math.sqrt(Y)); E1.append((v1-s1*Y)/math.sqrt(Y))
E0=np.array(E0);E1=np.array(E1)
print('ln Y',math.log(Y))
print('chi0 : mediane |E|/sqrt(y)',np.median(abs(E0)),' moyenne quadratique',math.sqrt((E0**2).mean()))
print('chi1 : mediane |E|/sqrt(y)',np.median(abs(E1)),' moyenne quadratique',math.sqrt((E1**2).mean()))
w=np.array([D-d for d in range(1,D+1)],float)
print('compensation chi0 : |Σ w E| / Σ w|E| =',abs((w*E0).sum())/(w*abs(E0)).sum())
print('compensation chi1 :',abs((w*E1).sum())/(w*abs(E1)).sum())
o=np.argsort(-abs(E0))[:6]; print([(int(i)+1,round(E0[i],1)) for i in o])
o=np.argsort(-abs(E1))[:6]; print([(int(i)+1,round(E1[i],1)) for i in o])

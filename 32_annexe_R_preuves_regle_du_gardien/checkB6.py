import math, numpy as np
H=300000; N=30
spf=np.zeros(H+1,dtype=np.int64)
for i in range(2,H+1):
    if spf[i]==0: spf[i::i][spf[i::i]==0]=i
C2=0.66016181584686957
C=C2/((1-1/4)*(1-1/16))
S=np.ones(H+1)
for h in range(1,H+1):
    x=h;v=C
    while x>1:
        p=spf[x]
        if N%p: v*=(p-1)/(p-2)
        while x%p==0: x//=p
    S[h]=v
phiN=8
for c,m,beta in [(10,3,math.log(3)/2),(6,5,math.log(5)/4),(2,15,0.0),(12,5,math.log(5)/4),(18,5,math.log(5)/4),(20,3,math.log(3)/2)]:
    for HH in (30000,100000,300000):
        hs=np.arange(1,HH)
        pos=hs[(hs-c)%N==0]; neg=hs[(hs+c)%N==0]
        F=((HH-pos)*(S[pos]-1)).sum()+((HH-neg)*(S[neg]-1)).sum()
        print(c,m,HH,round(F/HH,5),round(-phiN/N*beta,5))

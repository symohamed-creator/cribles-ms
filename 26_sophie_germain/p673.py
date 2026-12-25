# Vérifie : 2^j·674 − 1 composé pour j < 11676, premier probable à j = 11676 (p = 673)
import sys
J=11676; k=674
alive=bytearray([1])*(J+1); alive[0]=0
def primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
for l in primes(30000)[1:]:
    if k%l==0: continue
    t=pow(k,-1,l); x=1
    for j in range(0,l):
        if x==t:
            # j ≡ j0 mod ord ; ord inconnu : marquer j0, j0+ord...
            o=1; y=2%l
            while y!=1: y=y*2%l; o+=1
            for jj in range(j,J+1,o):
                if (k<<jj)-1!=l: alive[jj]=0
            break
        x=x*2%l
cand=[j for j in range(1,J+1) if alive[j]]
print("candidats après crible :",len(cand),flush=True)
found=[]
for j in cand:
    n=(k<<j)-1
    if pow(3,n-1,n)==1:
        found.append(j); print("PRP à j =",j,"chiffres",len(str(n)),flush=True)
        break
print("premier j PRP :",found)

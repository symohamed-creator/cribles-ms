from math import gcd, isqrt
N0=2*10**6
sv=bytearray([1])*(N0+1); sv[0]=sv[1]=0
for i in range(2,isqrt(N0)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(sv[i*i::i]))
import itertools
pc=list(itertools.accumulate(sv))
def primepi(x): return pc[x]
def isprime(n): return sv[n]==1
def primerange(a,b): return [i for i in range(max(a,2),b) if sv[i]]
def factorint(n):
    f={};d=2
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1;n//=d
        d+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def L(a,p):
    a%=p
    if a==0: return 0
    return 1 if pow(a,(p-1)//2,p)==1 else -1

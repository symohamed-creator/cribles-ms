import sys
from rung import run
from math import log,gcd
def phi(n):
    r=n;p=2;m=n
    while p*p<=m:
        if m%p==0:
            r-=r//p
            while m%p==0:m//=p
        p+=1
    if m>1:r-=r//m
    return r
def kstar(N,c1,c2,Hs,A=1,B=1):
    rho=N/phi(N)
    return [(round(rho*f,5),round(rho*rho*k,5)) for f,k in run(N,c1,c2,Hs,A,B)]
if __name__=="__main__":
    N=int(sys.argv[1]);c1=int(sys.argv[2]);c2=int(sys.argv[3])
    print(N,c1,c2,kstar(N,c1,c2,[int(x) for x in sys.argv[4:]]))

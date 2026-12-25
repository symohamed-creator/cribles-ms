import numpy as np
D=13
comp=np.fromfile('comp3.bin',dtype=np.uint8)
def mu(n):
    r=1;d=2;m=n
    while d*d<=m:
        if m%d==0:
            m//=d
            if m%d==0: return 0
            r=-r
        d+=1
    if m>1: r=-r
    return r
def gauss(n,q=3): return sum(mu(d)*q**(n//d) for d in range(1,n+1) if n%d==0)//n
def codes(n): return np.arange(3**n,2*3**n)
def digits(c,n):
    out=[]
    for i in range(n+1): out.append(c%3); c=c//3
    return np.array(out)  # shape (n+1, len)
def vals(c,n):
    d=digits(c,n)
    v0=d[0]%3
    v1=d.sum(0)%3
    v2=sum(d[i]*(2**i) for i in range(n+1))%3
    return v0,v1,v2
def irr(n): c=codes(n); return c[comp[c]==0]

import math,sys
def primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
for X,zs in ((1e8,[7,31,97,1009,10007,14143]),(1e9,[7,31,97,1009,10007,44711])):
    h=8*(int(math.sqrt(X))//8); H=h//6
    for z in zs:
        P=[p for p in primes(z) if p>=5]
        dens=1.0;C=1.0
        for p in P: dens*=1-1/p; C*=p*(p-2)/(p-1)**2
        # spf for k<H
        S=0.0
        sp=list(range(H+1))
        for p in primes(H):
            for j in range(p,H+1,p):
                if sp[j]==j: sp[j]=p
        Pz=set(P)
        for k in range(1,H):
            f=C; m=k; last=0
            while m>1:
                p=sp[m]
                if p!=last and p in Pz: f*=(p-1)/(p-2)
                last=p; m//=p
            S+=2*(H-k)*(f-1)
        print(f"X={X:g} z={z}: Var/moyenne predite = {1+dens*(S/H-1):.4f}")

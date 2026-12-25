import numpy as np
D=24
comp=np.fromfile('comp2.bin',dtype=np.uint8)
def mu(n):
    r=1;d=2;m=n
    while d*d<=m:
        if m%d==0:
            m//=d
            if m%d==0: return 0
            r=-r
        d+=1
    return -r if m>1 else r
def gauss(n): return sum(mu(d)*2**(n//d) for d in range(1,n+1) if n%d==0)//n
def irr(n):
    c=np.arange(1<<n,2<<n,dtype=np.int64); return c[comp[c]==0]
def modw(c):  # residue mod x^2+x+1 : reduce via x^2 = x+1 ; compute bits
    r=np.zeros_like(c); x=c.copy(); # use evaluation at w: x^k mod (x^2+x+1) cycles period 3: 1, x, x+1
    a=np.zeros_like(c); b=np.zeros_like(c)  # residue a + b x
    k=0
    while (x>0).any():
        bit=x&1
        m=k%3
        if m==0: a^=bit
        elif m==1: b^=bit
        else: a^=bit; b^=bit
        x>>=1; k+=1
    return a+2*b   # 1 -> '1', 2 -> 'x', 3 -> 'x+1', 0 -> dead
ok=all(len(irr(n))==gauss(n) for n in range(1,D+1)); print('gauss ok',ok)
for n in range(3,D+1):
    r=modw(irr(n)); print(n,[int((r==k).sum()) for k in (1,2,3)], int((r==0).sum()))
cnt={n:{k:int((modw(irr(n))==k).sum()) for k in (1,2,3)} for n in range(1,D+1)}
# group: 1, x, x+1 ; multiplication table in F4*: x^2 = x+1 ; represent as exponent e: 1->0, x->1, x+1->2
E={1:0,2:1,3:2}; INV={0:1,1:2,2:3}
ok=True
for n in range(1,D+1):
    for a in (1,2,3):
        psi=0
        for k in range(1,n+1):
            if n%k: continue
            m=n//k
            for c,num in cnt[m].items():
                if INV[(E[c]*k)%3]==a: psi+=m*num
        pred=(2**n-2*(n%2==0)-3*(a==1)+1)/3
        if abs(psi-pred)>1e-9: ok=False; print('bad',n,a,psi,pred)
print('psi formula F2 ok',ok)

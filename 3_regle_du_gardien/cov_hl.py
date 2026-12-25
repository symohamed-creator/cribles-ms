# Somme exacte des series singulieres centrees dans une progression : tranche la question de la regle du gardien sous Hardy-Littlewood.
import numpy as np, math, sys
def run(N,Hmax):
    PN=[p for p in range(2,N+1) if N%p==0 and all(p%d for d in range(2,p))]
    M=Hmax
    spf=np.zeros(M+1,dtype=np.int64)
    for p in range(2,M+1):
        if spf[p]==0: spf[p::p][spf[p::p]==0]=p
    # facteur f(h) = prod_{p|h, p !| N} (p-1)/(p-2)
    f=np.ones(M+1)
    for p in np.unique(spf[2:]):
        if N%p==0: continue
        f[p::p]*= (p-1)/(p-2)
    # C_N = prod_{p !| N} (1-1/(p-1)^2), par produit jusqu'a 10^7 + queue
    ps=[p for p in np.unique(spf[2:]) if N%p]
    big=np.arange(2,2*10**7); 
    C=np.exp(sum(math.log1p(-1/(p-1)**2) for p in ps))
    s=np.ones(2*10**7,bool); s[:2]=0
    for i in range(2,int((2*10**7)**.5)+1):
        if s[i]: s[i*i::i]=0
    extra=[p for p in np.nonzero(s)[0] if p>M]
    C*=math.exp(np.sum(np.log1p(-1/(np.array(extra,dtype=float)-1)**2)))
    S=C*f  # S^(N)(h) pour h>=1
    phi=1
    for p in PN: phi*=p-1
    out=[]
    for c in range(1,N):
        if math.gcd(c,N)==N: continue
    return S,C,phi,PN
def F(S,N,c,H):
    # somme sur h = c mod N, 0<|h|<H, poids (H-|h|)
    tot=0.0
    for sgn_c in (c%N, (-c)%N):   # h>0 avec h=c, et h<0 : -h = -c mod N
        hs=np.arange(sgn_c if sgn_c else N, H, N)
        tot+=np.sum((H-hs)*(S[hs]-1))
    return tot
if __name__=='__main__':
    N=int(sys.argv[1]); Hmax=int(sys.argv[2])
    S,C,phi,PN=run(N,Hmax)
    print('N',N,'phi',phi,'C_N',C)
    from math import gcd, log
    cs=sorted(set(min(c,N-c) for c in range(1,N) if gcd(c,N)<N and c%2==0))  # b-a pair (colonnes impaires)
    for c in cs:
        m=N//gcd(c,N); 
        # Lambda(m)
        pf=[p for p in PN if m%p==0]; Lam=log(pf[0]) if len(pf)==1 else 0.0
        phim=1
        for p in pf: phim*=p-1
        target=-(phi/N)*Lam/phim
        vals=[F(S,N,c,H)/H for H in (10**3,10**4,10**5,Hmax)]
        print(f'c={c:3d} m={m:4d} cible {target:+.5f} | F/H a H=1e3,1e4,1e5,{Hmax:.0e}:',' '.join(f'{v:+.5f}' for v in vals))

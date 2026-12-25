import math,sys
N=30; cs=[1,7,11,13,17,19,23,29]; CN=0.938896804759992
def S(h):
    h=abs(h); v=CN; p=7; x=h
    # facteurs premiers >=7 de h
    d=2
    fs=set()
    y=h
    while d*d<=y:
        while y%d==0: fs.add(d); y//=d
        d+=1
    if y>1: fs.add(y)
    for p in fs:
        if p>=7: v*=(p-1)/(p-2)
    return v
def F(H,c):
    t=0.0
    for h in range(-H+1,H):
        if h!=0 and (h-c)%N==0: t+=(H-abs(h))*(S(h)-1)
    return t
def primes(n):
    s=bytearray([1])*(n+1);s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
def lam_phi(m):
    for p in (2,3,5):
        if m%p==0:
            mm=m
            while mm%p==0: mm//=p
            return (math.log(p)/(m-m//p)) if mm==1 else 0.0
    return 0.0
def run(fn):
    L=open(fn).read().split('\n'); i=0; out=[]
    Fc={}
    while i<len(L):
        if L[i].startswith('z '):
            w=L[i].split(); z=float(w[1]); H=int(w[3]); dens=float(w[7])
            M=[list(map(float,L[i+1+r].split())) for r in range(8)]; i+=9
            if H not in Fc: Fc[H]={c:F(H,c) for c in range(N) if math.gcd(c,N)!=N}
            num=den=0; byM={}
            for a in range(8):
                for b in range(8):
                    if a==b: continue
                    c=(cs[b]-cs[a])%N; pred=(N/8)*Fc[H][c]/H
                    num+=M[a][b]*pred; den+=pred*pred
                    m=N//math.gcd(c,N); byM.setdefault(m,[]).append((M[a][b],pred))
            deff=num/den
            V=1.0
            for p in primes(int(z)): V*=1-1/p
            u=math.log(3e9)/math.log(z)
            out.append((z,H,u,dens,V,deff,{m:(sum(x for x,_ in v)/len(v),sum(y for _,y in v)/len(v)) for m,v in byM.items()}))
        else: i+=1
    return out
for fn in sys.argv[1:]:
    for z,H,u,dens,V,deff,bm in run(fn):
        print("z=%6.0f H=%5d u=%.2f densite=%.5f V(z)=%.5f  delta_eff=%.5f  eff/dens=%.3f eff/V=%.3f | m3 %.4f/%.4f m5 %.4f/%.4f m15 %.4f/%.4f"%(z,H,u,dens,V,deff,deff/dens,deff/V,
          bm[3][0],bm[3][1],bm[5][0],bm[5][1],bm[15][0],bm[15][1]))

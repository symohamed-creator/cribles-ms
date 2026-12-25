# Goldbach des colonnes : r(M; c) = #{(a,b) premiers > plus grand gardien, a ≡ c (mod N), a + b = M} (couples ordonnés)
import numpy as np, math, sys
N=int(sys.argv[1]); X=int(sys.argv[2])
s=np.ones(X+1,bool); s[:2]=False
for p in range(2,int(X**.5)+1):
    if s[p]: s[p*p::p]=False
gard=[p for p in (2,3,5,7,11,13) if N%p==0]; s[gard]=False
cols=[c for c in range(1,N) if math.gcd(c,N)==1]
L=1<<int(math.ceil(math.log2(2*X+2)))
def vec(c):
    v=np.zeros(X+1,np.float32); idx=np.arange(c,X+1,N); v[idx]=s[idx]; return v
mins={m:np.full(len(range(m,X+1,N)),1e18) for m in range(0,N,2)}
for i,c in enumerate(cols):
    Fc=np.fft.rfft(vec(c).astype(np.float64),L)
    for d in cols[i:]:
        Fd=Fc if d==c else np.fft.rfft(vec(d).astype(np.float64),L)
        r=np.rint(np.fft.irfft(Fc*Fd,L)[:X+1])
        m=(c+d)%N; sel=np.arange(m,X+1,N)
        mins[m][:len(sel)]=np.minimum(mins[m][:len(sel)],r[sel])
C2=0.6601618158468696
def S(M):
    r=2*C2; m=M
    while m%2==0: m//=2
    p=3
    while p*p<=m:
        if m%p==0:
            r*=(p-1)/(p-2)
            while m%p==0: m//=p
        p+=2
    if m>1: r*=(m-1)/(m-2)
    return r
def R(M): return np.prod([p-1 if M%p==0 else p-2 for p in gard if p>2])
def Li2(M):
    t=np.linspace(2.5,M-2.5,20001); return np.trapezoid(1/(np.log(t)*np.log(M-t)),t)
le=lo1=0

for m,mn in mins.items():
    Ms=np.arange(m,X+1,N)[:len(mn)]
    ok=Ms>2*max(gard)+2
    z=Ms[ok&(mn<1)]; o=Ms[ok&(mn<2)]
    if len(z): le=max(le,z.max())
    if len(o): lo1=max(lo1,o.max())
print("MS-%d, M ≤ %.1e : dernier M avec un couple ouvert vide = %d ; avec un couple ≤ 1 écriture = %d"%(N,X,le,lo1))
rng=np.random.default_rng(1); Mg=np.arange(X//2,X+1,2); sample=rng.choice(Mg,300,replace=False)
rat=[]
for M in sample:
    m=M%N; v=mins[m][(M-m)//N]; pred=S(M)*Li2(M)/R(M); rat.append(v/pred)
rat=np.array(rat)
print("   couple le plus pauvre ÷ prévu, 300 M de [X/2, X] : min %.3f, moyenne %.3f"%(rat.min(),rat.mean()))

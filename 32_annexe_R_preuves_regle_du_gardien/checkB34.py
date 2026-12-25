from fractions import Fraction as Fr
from itertools import combinations
N=30; z=13; ps=[p for p in range(2,z+1) if all(p%q for q in range(2,p))]
P=1
for p in ps: P*=p
S=[all(n%p for p in ps) for n in range(P)]
W=Fr(1)
for p in ps:
    if N%p: W*=Fr(p-1,p)
def Sz(*hs):
    v=Fr(1)
    for p in ps:
        if N%p==0: continue
        nu=len({0,*[h%p for h in hs]})
        v*=Fr(p-nu,p)/Fr(p-1,p)**(len(hs)+1)
    return v
units=[a for a in range(N) if all(a%p for p in (2,3,5))]
def counts(H):
    Y={a:[0]*P for a in units}
    # Y_a(t) = #{n in S, t<n<=t+H, n≡a}
    for t in range(P):
        for n in range(t+1,t+H+1):
            nn=n%P
            if S[nn] and n%N in Y: Y[n%N][t]+=1
    return Y
def E(x): return Fr(sum(x),P)
for H in (30,41):
    Y=counts(H); ok=True
    for a,b in [(1,7),(1,11),(1,13),(7,29),(1,29)]:
        cov=E([Y[a][t]*Y[b][t] for t in range(P)])-E(Y[a])*E(Y[b])
        c=(b-a)%N
        s=sum((H-abs(h))*(Sz(h)-1) for h in range(-H+1,H) if h and (h-c)%N==0)
        EN=sum(H-abs(h) for h in range(-H+1,H) if h and (h-c)%N==0)-Fr(H*H,N)
        rhs=W*W/N*(s+EN)
        ok&=(cov==rhs)
    print('paires H=%d'%H, ok)
for H in (30,45):
    Y=counts(H); ok=True
    for a1,a2,a3 in [(1,7,13),(1,11,19),(7,17,23)]:
        y1,y2,y3=Y[a1],Y[a2],Y[a3]
        k3=E([y1[t]*y2[t]*y3[t] for t in range(P)])-E([y1[t]*y2[t] for t in range(P)])*E(y3)-E([y1[t]*y3[t] for t in range(P)])*E(y2)-E([y2[t]*y3[t] for t in range(P)])*E(y1)+2*E(y1)*E(y2)*E(y3)
        c1=(a2-a1)%N;c2=(a3-a1)%N;K=Fr(0)
        for h1 in range(-H+1,H):
            if (h1-c1)%N: continue
            for h2 in range(-H+1,H):
                if (h2-c2)%N: continue
                w=H-(max(0,h1,h2)-min(0,h1,h2))
                if w<=0: continue
                K+=w*(Sz(h1,h2)-Sz(h1)-Sz(h2)-Sz(h2-h1)+2)
        ok&=(k3==W**3/N*K)
    print('triplets H=%d'%H, ok)

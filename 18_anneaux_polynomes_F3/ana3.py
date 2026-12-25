import itertools, math, numpy as np, json, sys
q=3
# --- polynomes sur F3 : listes de coefficients (bas -> haut)
def trim(a):
    a=[x%3 for x in a]
    while a and a[-1]==0: a.pop()
    return a
def pmod(a,b):
    a=trim(a); b=trim(b); inv=1 if b[-1]==1 else 2
    while len(a)>=len(b):
        c=(a[-1]*inv)%3; s=len(a)-len(b)
        for i in range(len(b)): a[s+i]=(a[s+i]-c*b[i])%3
        a=trim(a)
    return a
def monics(d):
    for t in itertools.product(range(3),repeat=d): yield list(t)+[1]
def irreds(maxd):
    out=[]
    for d in range(1,maxd+1):
        for f in monics(d):
            if all(pmod(f,p)!=[] for p in out if 2*(len(p)-1)<=d): out.append(f)
    return out
IR=irreds(5)
def I(d): return sum(mu(k)*q**(d//k) for k in range(1,d+1) if d%k==0)//d
def mu(k):
    r=1;x=k;p=2
    while p*p<=x:
        if x%p==0:
            x//=p
            if x%p==0: return 0
            r=-r
        p+=1
    if x>1: r=-r
    return r
QP=[[0,1],[2,1],[1,1],[1,0,1]]   # T, T-1, T-2 (= T+2, T+1), T^2+1
def isQ(p): return p in QP
CQ=1.0
for d in range(1,60):
    e = 3 if d==1 else (1 if d==2 else 0)
    CQ*= (1-1/(q**d-1)**2)**(I(d)-e)
def S(g):
    v=CQ
    for p in IR:
        if isQ(p): continue
        if 2*(len(p)-1)>len(g)-1+1 and len(p)-1>len(g)-1: continue
        if pmod(g,p)==[]: N=q**(len(p)-1); v*=(N-1)/(N-2)
    return v
# residus d'un g : (g(0), g(1), g(2), g(i) dans F9 = (re, im))
def res(g):
    g0=g[0]%3 if g else 0
    g1=sum(g)%3; g2=sum(c*(2**i) for i,c in enumerate(g))%3
    re=im=0
    for k,c in enumerate(g):
        s=1 if (k//2)%2==0 else 2
        if k%2==0: re=(re+s*c)%3
        else: im=(im+s*c)%3
    return (g0,g1,g2,re,im)
def Ftab(hp):
    F={}
    for t in itertools.product(range(3),repeat=hp):
        g=trim(list(t))
        if not g: continue
        r=res(g); F[r]=F.get(r,0.0)+S(g)-1
    return F
# log discret F9*, generateur 1+i
lg={}; a,b=1,0
for j in range(8):
    lg[(a,b)]=j; a,b=(a-b)%3,(a+b)%3
ex={j:k for k,j in lg.items()}
def comps(cls):
    a0=cls%2+1; a1=(cls//2)%2+1; a2=(cls//4)%2+1; z=ex[cls//8]
    return a0,a1,a2,z
results={}
for fn in sys.argv[1:]:
    L=open(fn).read().split('\n')
    n,hp,NI,tot=[int(x) for x in L[0].split()[1::2]]
    S1=np.zeros(64); S2=np.zeros((64,64))
    for l in L:
        if l.startswith('S1 '): a,v=l.split()[1:]; S1[int(a)]=float(v)
        if l.startswith('S2 '): w=l.split(); S2[int(w[1])]=list(map(float,w[2:]))
    m=S1/NI; C=S2/NI-np.outer(m,m); M=C/m[:,None]   # cov / moyenne (ligne a)
    delta=tot/q**n
    F=Ftab(hp)
    pred=np.zeros((64,64)); first=np.zeros((64,64)); typ={}
    for x in range(64):
        for y in range(64):
            if x==y: continue
            A=comps(x); B=comps(y)
            c=((B[0]-A[0])%3,(B[1]-A[1])%3,(B[2]-A[2])%3,(B[3][0]-A[3][0])%3,(B[3][1]-A[3][1])%3)
            pred[x,y]=delta*(243/64)*F.get(c,0.0)
            diff=[i for i in range(3) if A[i]!=B[i]]+([3] if A[3]!=B[3] else [])
            if len(diff)==1:
                k=diff[0]; first[x,y]=-(1/2 if k<3 else 2/8)/n; typ[(x,y)]='T1' if k<3 else 'T2'
            else: typ[(x,y)]='M'
    out={}
    for t in ('T1','T2','M'):
        pairs=[(x,y) for (x,y),v in typ.items() if v==t]
        out[t]=(np.mean([M[x,y] for x,y in pairs]), np.mean([pred[x,y] for x,y in pairs]), np.mean([first[x,y] for x,y in pairs]), np.std([M[x,y] for x,y in pairs])/math.sqrt(len(pairs)))
    # spectre : projection sur les caracteres
    chars=[]
    for e0 in (0,1):
        for e1 in (0,1):
            for e2 in (0,1):
                for k in range(8):
                    def ch(cls,e0=e0,e1=e1,e2=e2,k=k):
                        a0,a1,a2,z=comps(cls)
                        s=((-1)**e0 if a0==2 else 1)*((-1)**e1 if a1==2 else 1)*((-1)**e2 if a2==2 else 1)
                        return s*np.exp(2j*math.pi*lg[z]*k/8)
                    v=np.array([ch(c) for c in range(64)])
                    degc=e0+e1+e2+(2 if k else 0)
                    lam=np.real(np.conj(v)@M@v)/64
                    lamp=np.real(np.conj(v)@(pred+np.eye(64)*0)@v)/64
                    chars.append((degc,lam,lamp))
    D=np.mean(np.diag(M))
    results[n]=dict(hp=hp,NI=NI,delta=delta,D=D,out=out,chars=chars)
    print(f"n={n} hp={hp} intervalles={NI} delta={delta:.5f}  diag={D:.4f}")
    for t in ('T1','T2','M'):
        a,b,c,e=out[t]; print(f"   {t}: mesure {a:+.5f} ± {e:.5f}   HL exact {b:+.5f}   1er ordre {c:+.5f}")
    byd={}
    for d,l,lp in chars: byd.setdefault(d,[]).append((l,lp))
    print("   spectre (hors diagonale) par degre du conducteur :",{d:(round(np.mean([a for a,_ in v])-D,4),round(np.mean([b for _,b in v]),4),len(v)) for d,v in sorted(byd.items())})
json.dump({str(k):{'hp':v['hp'],'NI':v['NI'],'delta':v['delta'],'D':v['D'],'out':v['out'],'chars':v['chars']} for k,v in results.items()},open('res3.json','w'))

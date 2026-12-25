# Zéros des fonctions L de Dirichlet (caractères primitifs) et course de Tchebychev sous LI
import numpy as np, math, cmath, sys, json
from scipy.special import loggamma, j0
from math import gcd
B=[1/6,-1/30,1/42,-1/30,5/66,-691/2730,7/6,-3617/510]
def hurwitz(s,a,N=80,M=8):
    s=np.asarray(s,dtype=complex)
    n=np.arange(N)[:,None]
    S=((n+a)**(-s[None,:])).sum(0); x=N+a
    S=S+x**(1-s)/(s-1)+x**(-s)/2
    poch=s.copy()
    for k in range(1,M+1):
        if k>1: poch=poch*(s+2*k-3)*(s+2*k-2)
        S=S+B[k-1]/math.factorial(2*k)*poch*x**(-s-2*k+1)
    return S
def Lfun(s,chi,q):
    s=np.asarray(s,dtype=complex)
    return sum(chi[a]*hurwitz(s,a/q) for a in chi if chi[a]!=0)*q**(-s)
def primitive_chars(q):
    # tous les caractères modulo q via les facteurs (q sans facteur carré impair ici, ou q=4)
    out=[]
    units=[a for a in range(1,q) if gcd(a,q)==1]
    # construction brute : homomorphismes via générateurs de chaque facteur premier
    fac=[]; m=q
    for p in [2,3,5,7,11,13]:
        if m%p==0:
            e=0
            while m%p==0: m//=p;e+=1
            fac.append(p**e)
    gens={4:3,3:2,5:2,7:3,11:2,13:2}
    def dlog(a,pe):
        g=gens.get(pe); 
        if pe==2: return 0
        k=0;x=1
        while x!=a%pe: x=x*g%pe;k+=1
        return k
    orders={pe:(pe//2 if pe==4 else pe-1) if pe!=2 else 1 for pe in fac}
    import itertools
    for js in itertools.product(*[range(orders[pe]) for pe in fac]):
        chi={a: complex(cmath.exp(2j*math.pi*sum(j*dlog(a,pe)/orders[pe] for j,pe in zip(js,fac)))) for a in units}
        cond=1
        for j,pe in zip(js,fac):
            if j!=0: cond*=pe
        out.append((js,chi,cond))
    return out
def prim(chi,q,cond):
    # caractère primitif modulo cond qui induit chi
    d={}
    for a in range(1,cond):
        if gcd(a,cond)!=1: continue
        for u in chi:
            if u%cond==a: d[a]=chi[u];break
    return d
def LprimeL1(chi_star,c,h=1e-4):
    Lp=Lfun([1+h],chi_star,c)[0]; Lm=Lfun([1-h],chi_star,c)[0]; L0=(Lp+Lm)/2
    return (Lp-Lm)/(2*h)/L0, L0
def zeros_of(chi_star,c,T=40,step=0.02):
    par=0 if abs(chi_star[c-1]-1)<1e-9 else 1
    t=np.arange(-T,T,step); s=0.5+1j*t
    L=Lfun(s,chi_star,c)
    lam=np.exp((s+par)/2*np.log(c/np.pi)+loggamma((s+par)/2))*L
    # phase constante : Lambda = eps conj(Lambda) sur la droite critique
    k=np.argmax(np.abs(lam)); eps=lam[k]/np.conj(lam[k]); rot=np.sqrt(eps)
    R=(lam/rot).real
    zs=[]
    for i in range(len(t)-1):
        if R[i]==0 or R[i]*R[i+1]<0:
            a,b=t[i],t[i+1]
            fa=R[i]
            for _ in range(40):
                m=(a+b)/2; sm=0.5+1j*m
                lm=np.exp((sm+par)/2*np.log(c/np.pi)+loggamma((sm+par)/2))*Lfun([sm],chi_star,c)[0]
                fm=(lm/rot).real
                if fa*fm<=0: b=m
                else: a=m; fa=fm
            zs.append((a+b)/2)
    return zs,par
if __name__=='__main__':
    q=int(sys.argv[1]); T=float(sys.argv[2]) if len(sys.argv)>2 else 40
    res={}
    for js,chi,cond in primitive_chars(q):
        if cond==1: continue
        cs=prim(chi,q,cond)
        z,par=zeros_of(cs,cond,T)
        lpl,L1=LprimeL1(cs,cond)
        b=math.log(cond/math.pi)-0.5772156649015329-(1+(1 if par==0 else -1))*math.log(2)+2*lpl.real
        bz=sum(1/(0.25+g*g) for g in z)
        res[str(js)]=dict(cond=cond,zeros=z,b=b,bz=bz,par=par,chi={str(k):[v.real,v.imag] for k,v in chi.items()})
        print(js,cond,'zeros',len(z),'first',[round(g,4) for g in z if g>0][:3],'b',round(b,5),'part zeros<=T',round(bz,5))
    json.dump(res,open(f'zeros_{q}.json','w'))

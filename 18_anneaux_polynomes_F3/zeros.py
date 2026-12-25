# Loi du gardien « en moyenne sur le degre » dans F3[T] : zeros des L(u, chi) modulo Q = T(T-1)(T-2)(T^2+1)
import itertools, math, cmath, numpy as np, json
q=3; PHI=64
lg={}; a,b=1,0
for j in range(8):
    lg[(a,b)]=j; a,b=(a-b)%3,(a+b)%3
def resid(f):  # f liste de coefficients bas->haut
    a0=f[0]%3; a1=sum(f)%3; a2=sum(c*(2**i) for i,c in enumerate(f))%3
    re=im=0
    for k,c in enumerate(f):
        s=1 if (k//2)%2==0 else 2
        if k%2==0: re=(re+s*c)%3
        else: im=(im+s*c)%3
    return a0,a1,a2,(re,im)
def cls_of(f):
    a0,a1,a2,z=resid(f)
    if a0==0 or a1==0 or a2==0 or z==(0,0): return None
    return (a0-1)+2*(a1-1)+4*(a2-1)+8*lg[z]
def comps(c): return (c%2,(c//2)%2,(c//4)%2,c//8)
CH=[(e0,e1,e2,k) for e0 in (0,1) for e1 in (0,1) for e2 in (0,1) for k in range(8)]
def chi(X,c):
    e0,e1,e2,k=X; s0,s1,s2,j=comps(c)
    return ((-1)**(e0*s0))*((-1)**(e1*s1))*((-1)**(e2*s2))*cmath.exp(2j*math.pi*j*k/8)
# coefficient de L(u,chi) de degre d : somme sur les unitaires de degre d
cnt={}
for d in range(0,5):
    v=[0]*64
    for t in itertools.product(range(3),repeat=d):
        f=list(t)+[1]; c=cls_of(f)
        if c is not None: v[c]+=1
    cnt[d]=v
# class of 2 (constant polynomial -1) for parity: chi even iff chi(cls(2))=1
c2=cls_of([2])
info=[]; allz=[]
for X in CH:
    if X==(0,0,0,0): continue
    coef=[sum(cnt[d][c]*chi(X,c) for c in range(64)) for d in range(5)]
    # polynome en u : sum coef[d] u^d ; zeros inverses alpha = 1/u
    p=np.array(coef[::-1]); 
    while abs(p[0])<1e-9: p=p[1:]
    roots=np.roots(p) if len(p)>1 else np.array([])
    alphas=[1/r for r in roots]
    big=[a for a in alphas if abs(abs(a)-math.sqrt(3))<1e-6]
    small=[a for a in alphas if abs(abs(a)-1)<1e-6]
    other=[a for a in alphas if a not in big and a not in small]
    degc=X[0]+X[1]+X[2]+(2 if X[3] else 0)
    even=abs(chi(X,c2)-1)<1e-9
    info.append(dict(X=X,degc=degc,even=even,N=len(big),Nsmall=len(small),other=len(other)))
    allz+= [(X,a) for a in big]
# simplicite et disjonction des zeros de module sqrt3
dup=0
for i in range(len(allz)):
    for j in range(i+1,len(allz)):
        if abs(allz[i][1]-allz[j][1])<1e-7: dup+=1
print("caracteres non triviaux:",len(info),"; zeros de module sqrt3:",len(allz),"; coincidences:",dup, "; autres modules:",sum(x['other'] for x in info))
tab={}
for x in info: tab.setdefault((x['degc'],x['even']),set()).add(x['N'])
for k in sorted(tab): print("deg cond",k[0],"pair" if k[1] else "impair","-> nombre de zeros",tab[k])
# matrice limite C(a,b) = (1/PHI^2) sum_chi chi(b/a) N(chi)
Nchi={x['X']:x['N'] for x in info}
def C(a,b):
    return sum(chi(X,b)*chi(X,a).conjugate()*Nchi[X] for X in Nchi).real/PHI**2
# types de paires
def typ(a,b):
    A=comps(a); B=comps(b); d=[i for i in range(4) if A[i]!=B[i]]
    return d
res={}
for a in range(64):
    for b in range(64):
        if a==b: continue
        d=typ(a,b); key=('T1' if d[0]<3 else 'T2') if len(d)==1 else ('M%d'%len(d))
        # opposee : b = 2a ?
        opp = (b==[c for c in range(64) if c==cls_mult(a)][0]) if False else None
        res.setdefault(key,[]).append(C(a,b)*PHI)
print("diag PHI*C(a,a) =",C(0,0)*PHI, "(moyenne des N =", np.mean(list(Nchi.values()))*63/64,")")
for k,v in sorted(res.items()): print(k, "PHI*C : moyenne %.5f, min %.5f, max %.5f, n=%d"%(np.mean(v),min(v),max(v),len(v)))
json.dump(dict(info=[dict(degc=x['degc'],even=bool(x['even']),N=x['N']) for x in info],dup=dup),open('zeros.json','w'))

# ---- Verification exacte par la formule explicite, et limite en moyenne sur le degre (avec coincidences)
Lroots={}
for X in CH:
    if X==(0,0,0,0): continue
    coef=[sum(cnt[d][c]*chi(X,c) for c in range(64)) for d in range(5)]
    p=np.array(coef[::-1])
    while abs(p[0])<1e-9: p=p[1:]
    Lroots[X]=[1/r for r in np.roots(p)] if len(p)>1 else []
def psi_chi(X,n): return -sum(a**n for a in Lroots[X])
# donnees : comptes d'irreductibles par classe et par degre
cntP={}
for d in range(1,18):
    fn=('p%d.txt'%d) if d<=12 else ('c%d.txt'%d)
    v=[0]*64
    for l in open(fn):
        if l.startswith('S1 '): a_,x=l.split()[1:]; v[int(a_)]=int(float(x))
    cntP[d]=v
def cpow(c,k):
    s0,s1,s2,j=comps(c); return (s0*k%2)+2*(s1*k%2)+4*(s2*k%2)+8*((j*k)%8)
# irreductibles diviseurs de Q exclus automatiquement (classe None) ; degre 1 : T,T-1,T-2 tous diviseurs -> 0 classes
def Psi_data(n):
    v=np.zeros(64)
    for d in range(1,n+1):
        if n%d: continue
        for c in range(64):
            if cntP[d][c]: v[cpow(c,n//d)]+=d*cntP[d][c]
    return v
maxerr=0
for n in range(3,18):
    v=Psi_data(n)
    tot=3**n - sum(dp for dp in (1,1,1,2) if n%dp==0)
    pred=np.array([ (tot + sum((chi(X,a).conjugate()*psi_chi(X,n)) for X in Lroots)).real/64 for a in range(64)])
    maxerr=max(maxerr,np.max(np.abs(pred-v)))
print("formule explicite contre comptes, n = 3..17 : ecart maximal",maxerr)
# limite de la moyenne sur n de 3^{-n} (Psi_a - moy)(Psi_b - moy) : angles rationnels -> moyenne sur une grande periode
Nn=5040; Cm=np.zeros((64,64))
big={X:[a for a in Lroots[X] if abs(abs(a)-math.sqrt(3))<1e-6] for X in Lroots}
for n in range(1,Nn+1):
    dev=np.array([ sum(chi(X,a).conjugate()*(-sum((al/math.sqrt(3))**n for al in big[X])) for X in Lroots) for a in range(64)])/64
    dev=dev.real
    Cm+=np.outer(dev,dev)
Cm/=Nn
out={}
for a in range(64):
    for b in range(64):
        d=typ(a,b) if a!=b else []
        if a==b: key='diag'
        elif len(d)==1: key='T1' if d[0]<3 else 'T2'
        else: key='M'
        out.setdefault(key,[]).append(Cm[a,b]*64)
for k,v in sorted(out.items()): print("limite vraie",k,"PHI*C moyenne %.5f min %.5f max %.5f"%(np.mean(v),min(v),max(v)))
np.save('Cm.npy',Cm)
simple=all(all(abs(r[i]-r[j])>1e-7 for i in range(len(r)) for j in range(i+1,len(r))) for r in big.values())
print("zeros simples dans chaque L :",simple)
# coincidences entre caracteres distincts : combien de caracteres partagent un zero
share=0
keys=list(big)
for i in range(len(keys)):
    for j in range(i+1,len(keys)):
        if any(abs(x-y)<1e-7 for x in big[keys[i]] for y in big[keys[j]]): share+=1
print("paires de caracteres distincts qui partagent un zero :",share,"sur",len(keys)*(len(keys)-1)//2)
angs=sorted(set(round((cmath.phase(a)/math.pi)%2,6) for v in big.values() for a in v))
print("angles distincts / pi :",len(angs), angs[:20])
# formule fermee du type moyen : -Lambda(m)/Phi(m) + 2/Phi - 1[b=-a]/(q-1)

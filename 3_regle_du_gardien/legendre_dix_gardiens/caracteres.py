# Les termes « hors J » sont-ils les sommes J_χ(u, v) = Σ_s χ(s)χ(s+u)χ(s+v) des autres caractères pairs χ modulo q ?
# Ajustement de κ sur toutes les orbites : modèle 1 = base + A·J (ψ seul) ; modèle 2 = base + tous les caractères pairs.
import sys, json, re, cmath, math
import numpy as np
def charge(fichier):
    if fichier.endswith('.json'):
        d=json.load(open(fichier)); return [(int(k.strip('()').split(',')[0]),int(k.strip('()').split(',')[1]),None,v) for k,v in d.items()]
    out=[]
    for l in open(fichier):
        m=re.match(r"\((\d+), (\d+)\) (-?\d+) (\d+) (-?[\d.]+)",l)
        if m: out.append((int(m[1]),int(m[2]),int(m[4]),float(m[5])))
    return out
def gen(q):
    for g in range(2,q):
        if all(pow(g,(q-1)//p,q)!=1 for p in range(2,q) if (q-1)%p==0 and all(p%d for d in range(2,p))): return g
def analyse(fichier,q,titre):
    data=charge(fichier); g=gen(q); ind={pow(g,j,q):j for j in range(q-1)}
    chi=lambda k,a: 0 if a%q==0 else cmath.exp(2j*math.pi*k*ind[a%q]/(q-1))
    def J(k,u,v): return sum(chi(k,s)*chi(k,s+u)*chi(k,s+v) for s in range(q))
    paires=[k for k in range(2,(q-1)//2+1,2)]           # caractères pairs non principaux, un par paire χ, χ̄
    y=np.array([d[3] for d in data]); w=np.array([d[2] if d[2] else 1 for d in data],float)
    cols1=[np.ones(len(data))]; cols2=[np.ones(len(data))]; noms=[]
    for k in paires:
        Jk=np.array([J(k,c1%q,c2%q) for c1,c2,_,_ in data])
        if 2*k==q-1:
            cols2.append(Jk.real); noms.append((k,'re'))
            cols1.append(Jk.real)
        else:
            cols2+= [Jk.real,Jk.imag]; noms+= [(k,'re'),(k,'im')]
    def fit(cols):
        X=np.array(cols).T; W=np.sqrt(w); c,*_=np.linalg.lstsq(X*W[:,None],y*W,rcond=None)
        r=y-X@c; ym=(w*y).sum()/w.sum(); R2=1-(w*r*r).sum()/(w*(y-ym)**2).sum(); return c,R2,np.abs(r).max(),len(cols)
    c1,R1,m1,n1=fit(cols1); c2,R2,m2,n2=fit(cols2)
    print(f"{titre} : {len(data)} orbites. ψ seul : {n1} paramètres, R² = {R1:.4f}, résidu max {m1:.5f} | tous les caractères pairs : {n2} paramètres, R² = {R2:.5f}, résidu max {m2:.6f}")
    # comparaison des coefficients à L(1, χ) / q^(3/2)
    def L1(k):
        tau=sum(chi(k,a)*cmath.exp(2j*math.pi*a/q) for a in range(1,q))
        return -(tau/q)*sum(chi(k,a).conjugate()*math.log(2*math.sin(math.pi*a/q)) for a in range(1,q))
    i=1; out=[]
    for k in paires:
        if 2*k==q-1: a=c2[i]; i+=1
        else: a=complex(c2[i],-c2[i+1]); i+=2      # Re(a J) = Re a·Re J − Im a·Im J
        L=L1(k); out.append((k,(q-1)//math.gcd(k,q-1),abs(a),abs(L),abs(a)/(abs(L)*q**-1.5)))
    for k,o,a,L,r in out: print(f"   χ d'ordre {o:2d} : |coefficient| {a:.6f}   |L(1,χ)| {L:.4f}   rapport en unités de L(1,χ)/q^(3/2) : {r:.3f}")
    return R1,R2
import sys
if len(sys.argv)>2: analyse(sys.argv[1],int(sys.argv[2]),sys.argv[3]); sys.exit()
analyse('/home/claude/baby/pistes5/orb_13.json',13,'q = 13, roue 78')
analyse('orb13_30.txt',13,'q = 13, roue 390')

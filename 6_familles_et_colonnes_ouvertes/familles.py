# Théorème des colonnes ouvertes : familles polynomiales, chaînes affines, familles exponentielles.
# Chaque formule est comparée à une énumération directe.
from math import gcd
from itertools import product
from fractions import Fraction
def premiers(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
def ordre(g,q):
    g%=q; k=1; x=g
    while x!=1: x=x*g%q; k+=1
    return k
G=[2,3,5,7,11,13]                     # gardiens du MS-30030
print("1) FAMILLES POLYNOMIALES : colonnes ouvertes = produit des (q - nombre de racines de f1...fk modulo q)")
fam={ "n, n²+1":[lambda x:x, lambda x:x*x+1],
      "n²+1":[lambda x:x*x+1],
      "n²+n+41":[lambda x:x*x+x+41],
      "p, p²+p+1":[lambda x:x, lambda x:x*x+x+1],
      "p, 2p+1, p²+2":[lambda x:x, lambda x:2*x+1, lambda x:x*x+2],
      "n³+2":[lambda x:x**3+2],
      "p, p+2, p+6, p+8":[lambda x:x, lambda x:x+2, lambda x:x+6, lambda x:x+8],
      "n²+n+2 (toujours pair)":[lambda x:x*x+x+2]}
for nom,fs in fam.items():
    out=[]
    for k in range(2,len(G)+1):
        N=1
        for q in G[:k]: N*=q
        formule=1
        for q in G[:k]:
            formule*=q-len({x for x in range(q) if any(f(x)%q==0 for f in fs)})
        if N<=30030:
            direct=sum(1 for r in range(N) if all(gcd(f(r),N)==1 for f in fs))
            assert direct==formule,(nom,N,direct,formule)
        out.append(formule)
    print(f"   {nom:28s} MS-6, 30, 210, 2310, 30030 :",out)
print("2) CHAINES AFFINES x -> ax + b : restes fermés modulo q = min(longueur, cycle de a), sauf cas dégénérés")
def fermes(a_num,a_den,b_num,b_den,l,q):       # énumération : x tel qu'un des l maillons soit multiple de q
    inv=lambda v:pow(v,-1,q)
    a=a_num*inv(a_den)%q; b=b_num*inv(b_den)%q; S=set()
    for x in range(q):
        y=x
        for i in range(l):
            if y==0: S.add(x); break
            y=(a*y+b)%q
    return len(S)
def formule(a_num,a_den,b_num,b_den,l,q):
    inv=lambda v:pow(v,-1,q)
    a=a_num*inv(a_den)%q; b=b_num*inv(b_den)%q
    if a==0: return 1 if (b!=0 or l==1) else 1                 # x = 0 seul (les maillons suivants valent b)
    if a==1: return min(l,q) if b!=0 else 1                    # progression arithmétique
    if (b*inv((1-a)%q))%q==0: return 1                         # point fixe nul : seul x = 0
    return min(l,ordre(a,q))
tests=0
for (an,ad,bn,bd,nom) in [(2,1,1,1,"Cunningham p -> 2p+1"),(2,1,-1,1,"deuxième espèce p -> 2p-1"),(3,2,1,2,"Collatz–Germain p -> (3p+1)/2"),
                          (1,1,6,1,"progression p, p+6, p+12…"),(1,1,30,1,"progression de raison 30"),(3,1,2,1,"p -> 3p+2"),(4,1,3,1,"p -> 4p+3"),(5,1,-4,1,"p -> 5p-4")]:
    lig=[]
    for q in [5,7,11,13,17,19,23,29,31]:
        if ad%q==0 or bd%q==0: continue
        for l in range(1,12):
            tests+=1; assert fermes(an,ad,bn,bd,l,q)==formule(an,ad,bn,bd,l,q),(nom,q,l)
        lig.append((q,ordre(an*pow(ad,-1,q),q) if (an*pow(ad,-1,q))%q not in (0,1) else '-'))
    print(f"   {nom:32s} cycle de a modulo q :",lig)
print("   cas comparés à l'énumération :",tests,", aucun écart")
print("3) FAMILLES EXPONENTIELLES c·g^n + d : la colonne ne dépend que de n modulo L = cycle de g sur la roue")
def expo(c,g,d,gard):
    gard=[q for q in gard if g%q]
    L=1
    for q in gard: L=L*ordre(g,q)//gcd(L,ordre(g,q))
    N=1
    for q in gard: N*=q
    ouverts=[n for n in range(1,L+1) if all((c*pow(g,n,q)+d)%q for q in gard)]
    # formule : q ferme la classe n = n_q (mod ord_q(g)) si -d/c est dans le cycle de g, rien sinon
    cond=[]
    for q in gard:
        if c%q==0: cond.append((q,0,None) if d%q else (q,1,'tous')); continue
        cible=(-d*pow(c,-1,q))%q; o=ordre(g,q); nq=next((n for n in range(o) if pow(g,n,q)==cible),None)
        cond.append((q,o,nq))
    ouv2=[n for n in range(1,L+1) if all(nq is None or (nq!='tous' and n%o!=nq) for q,o,nq in cond)]
    assert ouverts==ouv2
    cols=len({(c*pow(g,n,N)+d)%N for n in range(1,L+1)})
    return L,len(ouverts),cols,cond
for (c,g,d,nom) in [(1,2,-1,"Mersenne 2^n - 1"),(1,2,1,"2^n + 1"),(3,2,1,"Proth 3·2^n + 1"),(3,2,-1,"Thabit 3·2^n - 1"),(1,10,-1,"10^n - 1 (repunits × 9)"),(1,3,-2,"3^n - 2"),(1,2,3,"2^n + 3")]:
    L,o,cols,cond=expo(c,g,d,[3,5,7,11,13])
    print(f"   {nom:24s} L = {L:4d}  exposants ouverts : {o:4d} sur {L} ({o/L:.3f})  colonnes visitées : {cols}")
print("   Recouvrements (aucun exposant ouvert : tout terme a un gardien) :")
for (c,g,d,gard,nom) in [(78557,2,1,[3,5,7,13,19,37,73],"Sierpiński 78557·2^n + 1"),(509203,2,-1,[3,5,7,13,17,241],"Riesel 509203·2^n - 1"),(78557,2,1,[3,5,7,13,19,37],"78557·2^n + 1 sans le gardien 73")]:
    L,o,cols,cond=expo(c,g,d,gard)
    print(f"   {nom:36s} gardiens {gard}  L = {L}  exposants ouverts : {o}")
print("4) EXPOSANTS CONTRAINTS : Fermat F_k = 2^(2^k) + 1, période en k = cycle du 2 modulo la partie impaire de L")
for N in (30,210,2310,30030):
    L=1
    for q in [q for q in G if N%q==0 and q!=2]: L=L*ordre(2,q)//gcd(L,ordre(2,q))
    Li=L
    while Li%2==0: Li//=2
    per=ordre(2,Li) if Li>1 else 1
    seq=[(pow(2,2**k,N)+1)%N for k in range(0,40)]
    pre=next(k for k in range(40) if all(seq[j]==seq[j+per] for j in range(k,40-per)))
    assert all(seq[j]==seq[j+per] for j in range(pre,40-per))
    vraie=min(p for p in range(1,per+1) if all(seq[j]==seq[j+p] for j in range(pre,40-p)))
    print(f"   MS-{N:<6d} L = {L:3d}  partie impaire {Li:3d}  période prévue {per}  observée {vraie}  à partir de k = {pre}  colonnes :",sorted(set(seq[pre:])))

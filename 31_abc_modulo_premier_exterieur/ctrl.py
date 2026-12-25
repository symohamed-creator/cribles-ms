import math, random, statistics as st
T=[tuple(map(int,l.split()[1:])) for l in open('triples8.txt')]; n=len(T)
P=[2,3,5,7,11,13,17,19]
U=[1]
for p in P:
    U=[u*p**k for u in U for k in range(0,80) if u*p**k<=10**18]
U.sort()
# contrôle 1 : paires (a, c) de S-unités premières entre elles, a < c, avec la même loi de taille que les égalités (c tiré parmi les c réels, a uniforme parmi les S-unités < c premières à c)
import bisect
random.seed(2)
def ctrl_pairs():
    out=[]
    for a0,b0,c in T:
        while True:
            a=U[random.randrange(bisect.bisect_left(U,c))]
            if math.gcd(a,c)==1 and math.gcd(c-a, 1)==1: break
        out.append((a,c))
    return out
def chi(xs,q):
    cnt=[0]*q
    for x in xs: cnt[x]+=1
    m=[x for x in range(q) if True]
    keep=[x for x in range(q) if x not in (0,)]   # pour le contrôle, seule la classe 0 est exclue
    return cnt
def chi2(xs,q,excl):
    cnt=[0]*q
    for x in xs: cnt[x]+=1
    cls=[x for x in range(q) if x not in excl]; E=len(xs)/len(cls)
    return sum((cnt[x]-E)**2/E for x in cls)/(len(cls)-1)
Q=[p for p in range(23,400) if all(p%d for d in range(2,int(p**.5)+1))]
eq=[chi2([a*pow(c,-1,q)%q for a,b,c in T],q,(0,1)) for q in Q]
cp=ctrl_pairs()
c1=[chi2([a*pow(c,-1,q)%q for a,c in cp],q,(0,)) for q in Q]
# contrôle 2 : c seul (une S-unité), et a seul
c2=[chi2([c%q for a,b,c in T],q,(0,)) for q in Q]
c3=[chi2([random.randrange(1,q) for _ in range(n)],q,(0,)) for q in Q]
print("χ²/ddl moyen sur %d premiers q (23 à 400) :"%len(Q))
print("  égalités x = a/c        : %.2f"%st.mean(eq))
print("  paires (a, c) sans a+b=c : %.2f"%st.mean(c1))
print("  c seul                  : %.2f"%st.mean(c2))
print("  tirages uniformes        : %.2f"%st.mean(c3))
# combien d'égalités distinctes de x mod q ? doublons de x à travers les triples (familles)
# contrôle 3 : paires distinctes (sans remise)
random.seed(3)
seen=set(); cpd=[]
for a0,b0,c in T:
    for _ in range(1000):
        a=U[random.randrange(bisect.bisect_left(U,c))]
        if math.gcd(a,c)==1 and (a,c) not in seen: break
    seen.add((a,c)); cpd.append((a,c))
c4=[chi2([a*pow(c,-1,q)%q for a,c in cpd],q,(0,)) for q in Q]
print("  paires distinctes sans a+b=c : %.2f"%st.mean(c4))
# par hauteur : petites (c < q) contre grandes (c > q²), q fixé
for q in (101,211,307):
    small=[a*pow(c,-1,q)%q for a,b,c in T if c<q]; big=[a*pow(c,-1,q)%q for a,b,c in T if c>q*q]
    mid=[a*pow(c,-1,q)%q for a,b,c in T if q<=c<=q*q]
    print("  q=%d : c<q (%d égalités) χ² %.2f ; q≤c≤q² (%d) χ² %.2f ; c>q² (%d) χ² %.2f ; doublons de x parmi c<q : %d"%(q,len(small),chi2(small,q,(0,1)),len(mid),chi2(mid,q,(0,1)),len(big),chi2(big,q,(0,1)),len(small)-len(set(small))))

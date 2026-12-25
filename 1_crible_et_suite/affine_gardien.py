# LISEZMOI : verifie la regle affine du gardien contre l'enumeration (partie 8).
from math import gcd
from functools import reduce
def prim(k):
    ps=[2,3,5,7,11,13,17,19,23]; return reduce(lambda a,b:a*b,ps[:k]),ps[:k]
def compte(N,k,l):            # #{a mod N : (a,N)=1 et (ka+l,N)=1}
    return sum(1 for a in range(N) if gcd(a,N)==1 and gcd(k*a+l,N)==1)
def formule(N,ps,k,l):
    r=N
    for q in ps:
        r = r*(q-1)//q if (k%q==0 or l%q==0) else r*(q-2)//q
    return r
print("N        (k,l)      compte exact   formule affine")
for n in range(1,6):
    N,ps=prim(n)
    for (k,l) in [(1,2),(1,4),(2,1),(1,6),(2,3),(3,2),(1,30)]:
        c=compte(N,k,l); f=formule(N,ps,k,l)
        print(f"{N:<8d} {str((k,l)):<10s} {c:<14d} {f:<10d} {'OK' if c==f else '*** ECART'}")
    print()
print("Groupe des colonnes de la roue 24 :")
U=[a for a in range(24) if gcd(a,24)==1]
print("  unites :",U,"  ordre :",len(U))
print("  tous d'ordre <=2 :",all((a*a)%24==1 for a in U), " => (Z/2)^3")
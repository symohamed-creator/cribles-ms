# Premiers q où les gardiens 2..19 engendrent un sous-groupe propre H de (Z/q)* : les égalités vivent alors dans H ∩ (1 − H).
import math
T=[tuple(map(int,l.split()[1:])) for l in open('triples8.txt')]
P=[2,3,5,7,11,13,17,19]
def isprime(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
def order_subgroup(q):
    # taille du sous-groupe engendré par P mod q (via indice : plus grand diviseur d de q−1 tel que chaque p soit une puissance d-ième)
    m=q-1; idx=1
    for d in range(2,m+1):
        if m%d==0 and all(pow(p,m//d,q)==1 for p in P): idx=d
    return m//idx, idx
found=[]
q=23
while len(found)<4 and q<3_000_000:
    if isprime(q):
        h,idx=order_subgroup(q) if all(pow(p,(q-1)//2,q)==1 for p in P) else (q-1,1)
        if idx>1: found.append((q,h,idx))
    q+=2
for q,h,idx in found:
    H=set(pow(1,1,q) for _ in [0]); g=None
    H={1}
    frontier=[1]
    while frontier:
        x=frontier.pop()
        for p in P:
            y=x*p%q
            if y not in H: H.add(y); frontier.append(y)
    open_cls=[x for x in H if (1-x)%q in H]
    xs=[a*pow(c,-1,q)%q for a,b,c in T]
    inside=sum(1 for x in xs if x in set(open_cls))
    print("q = %d : H d'indice %d (%d éléments) ; classes ouvertes H ∩ (1 − H) : %d sur %d, soit %.3f (|H|²/q² prévu %.3f) ; égalités dedans : %d/%d"%(q,idx,len(H),len(open_cls),q-2,len(open_cls)/(q-2),(len(H)/q)**2,inside,len(xs)))

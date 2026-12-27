# Familles exponentielles : gardiens des exposants de Mersenne, Fermat, recouvrements de Sierpiński et Riesel
import math, json
from sympy import isprime, primerange, n_order, factorint
res = {}
# 1. gardien d'un exposant n : plus petit premier q tel que q | 2^n - 1 (ord_q(2) | n)
def gardien_mersenne(n, borne=10**7):
    """gardien de l'exposant n : plus petit premier q qui divise 2^n - 1 (c'est-à-dire ord_q(2) | n)"""
    M = (1 << n) - 1
    if n == 1: return None
    for q in primerange(3, borne):
        if q * q > M: return M
        if pow(2, n, q) == 1: return q
    return M if isprime(M) else None
def plus_petit_facteur_Mp(p, borne=10**9):
    """p premier : M_p premier, ou son plus petit facteur q = 2kp + 1, q ≡ ±1 mod 8 (None s'il dépasse la borne)"""
    M = (1 << p) - 1
    if isprime(M): return M
    k = 1
    while True:
        q = 2 * k * p + 1
        if q > borne: return None
        if q % 8 in (1, 7) and pow(2, p, q) == 1 and isprime(q): return q
        k += 1
expo = {}
for n in range(2, 65):
    g = gardien_mersenne(n)
    expo[n] = g
gard_prem = {}
for p in primerange(2, 128):
    q = plus_petit_facteur_Mp(p, borne=10**9) if p > 2 else 3
    gard_prem[p] = q
print("gardien de chaque exposant n (plus petit facteur de 2^n - 1) :")
print({n: (g if g is None or g < 10**12 else 'M_n') for n, g in expo.items()})
print("exposants premiers p : plus petit facteur de M_p (M = premier de Mersenne)")
for p, q in gard_prem.items():
    M = (1 << p) - 1
    print(f"  p={p:3d} ord : {'M_p PREMIER' if q == M else q}  {'' if q in (None, M) else ('≡1 mod 2p' if (q - 1) % (2 * p) == 0 else '??')}")
# ordre d'arrivée des exposants premiers : l tombe à son gardien q_l, plus petit facteur de 2^l - 1 ;
# on range les premiers l <= 61 par q_l croissant (exposant de Mersenne : q_l = 2^l - 1, le plus tard possible)
arrivee = sorted(((l, gard_prem[l]) for l in primerange(2, 62)), key=lambda t: t[1])
print("ordre d'arrivée des premiers l <= 61 (l, gardien q_l) :",
      [(l, q if q < (1 << l) - 1 else 'M_l') for l, q in arrivee])
res['gardien_exposant'] = {n: (str(g) if g is not None else None) for n, g in expo.items()}
res['plus_petit_facteur_Mp'] = {p: str(q) if q is not None else None for p, q in gard_prem.items()}
res['arrivee'] = arrivee
# 2. Fermat
fact = {5: 641, 6: 274177, 7: 59649589127497217, 8: 1238926361552897, 9: 2424833, 10: 45592577, 11: 319489,
        12: 114689, 13: 2710954639361, 15: 1214251009, 16: 825753601, 17: 31065037602817, 18: 13631489,
        19: 70525124609, 21: 4485296422913, 23: 167772161}
ferm = {}
for k in range(0, 5):
    F = (1 << (1 << k)) + 1
    ferm[k] = ('premier', F, isprime(F))
for k, q in fact.items():
    x = 2
    for _ in range(k): x = x * x % q
    ok = (x == q - 1)
    ferm[k] = ('facteur', q, ok, (q - 1) % (1 << (k + 2)) == 0, isprime(q))
for k in sorted(ferm): print("F_%d :" % k, ferm[k])
# minimalité pour les petits facteurs : aucun q = j 2^(k+2) + 1 premier plus petit ne divise F_k
for k in (5, 6, 9, 10, 11, 12, 15, 16, 18, 23):
    q0 = fact[k]; step = 1 << (k + 2); mini = True
    for q in range(step + 1, q0, step):
        if isprime(q):
            x = 2
            for _ in range(k): x = x * x % q
            if x == q - 1: mini = False; print("plus petit pour F_%d :" % k, q); break
    print(f"F_{k} : {q0} est le plus petit facteur ? {mini}")
# chaque gardien ne sert qu'une fois : q | F_k  <=> ord_q(2) = 2^(k+1)
for k, q in fact.items():
    o = n_order(2, q)
    assert o == 1 << (k + 1), (k, q, o)
print("ord_q(2) = 2^(k+1) pour chaque facteur listé : vérifié")
res['fermat'] = {k: [str(v) for v in ferm[k][1:2]] for k in ferm}
# 3. recouvrements
def couverture(k, signe, Q):
    ords = {q: n_order(2, q) for q in Q}
    L = math.lcm(*ords.values())
    roue = []
    for n in range(L):
        qs = [q for q in Q if (k * pow(2, n, q) + signe) % q == 0]
        roue.append(qs)
    return ords, L, roue
for nom, k, sg, Q in (("Sierpinski 78557", 78557, 1, [3, 5, 7, 13, 19, 37, 73]), ("Riesel 509203", 509203, -1, [3, 5, 7, 13, 17, 241])):
    ords, L, roue = couverture(k, sg, Q)
    vides = [n for n in range(L) if not roue[n]]
    dens = sum(1 / o for o in ords.values())
    # classes couvertes par chaque q : n ≡ r mod ord
    classes = {q: sorted({n % ords[q] for n in range(L) if q in roue[n]}) for q in Q}
    print(nom, "ordres", ords, "cycle", L, "colonnes non couvertes", vides, "somme des 1/ord =", round(dens, 4), "classes", classes)
    print("   premier gardien de chaque colonne :", [min(r) for r in roue])
    res[nom] = dict(ordres=ords, cycle=L, roue=[min(r) for r in roue], classes={str(q): c for q, c in classes.items()})
json.dump(res, open('resultats/expo.json', 'w'), indent=1, default=str)

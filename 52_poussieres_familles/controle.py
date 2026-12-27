#!/usr/bin/env python3
"""
controle.py — contrôles indépendants des résultats de l'encart IV de la partie 4 (chaque famille a sa poussière).

1. Familles jusqu'à 10^8 : crible numpy, comptes cumulés comparés à resultats/familles_1e11.txt.
2. Marches : paires de jumeaux, cousins et sexy de chaque marche p² → q² (q² ≤ 10^8), comparées à
   resultats/marches_familles.txt.
3. Polynômes jusqu'à n = 10^7 par la poussière elle-même : chaque gardien q raye les n où il divise
   n² + 1 (ou n² + n + 41), sauf si la valeur vaut q ; les survivants sont exactement les n où la valeur est
   première (escalier : un composé a un facteur au plus égal à sa racine). Comparé à resultats/polynomes_1e8.txt.
4. Colonnes ouvertes des MS-6 à MS-2310 : énumération directe, et produit ∏(p − ν(p)) (théorème chinois).
5. Constantes : valeurs connues de la littérature et relations exactes entre familles.
6. Exposants : facteurs de Fermat, plus petits facteurs de M_p, gardiens des exposants, recouvrements de
   Sierpiński (78 557·2^n + 1) et de Riesel (509 203·2^n − 1), avec leur minimalité.
7. Loi de Mersenne : sommes de Lenstra–Pomerance–Wagstaff et de Gillies recalculées.

Usage : python3 controle.py      (deux minutes environ ; numpy requis, 1 Go de mémoire)
"""
import json
import math
import sys
from itertools import combinations

import numpy as np

R = 'resultats/'
echecs = []
nb = 0


def verifie(cond, msg):
    global nb
    nb += 1
    if not cond:
        echecs.append(msg)
        print('  ÉCHEC :', msg)


def miller_rabin(n):
    """déterministe pour n < 3,3·10^24 (13 premières bases premières), probable au-delà"""
    if n < 2:
        return False
    petits = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    for p in petits:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in petits:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


# ---------------------------------------------------------------------------------------------------
print('1. Familles jusqu\'à 10^8 (crible numpy indépendant)')
N = 2 * 10**8 + 16
crible = np.ones(N + 1, dtype=bool)
crible[:2] = False
crible[4::2] = False
for i in range(3, math.isqrt(N) + 1, 2):
    if crible[i]:
        crible[i * i::2 * i] = False
P = np.nonzero(crible[:10**8 + 1])[0]
membres = {
    'jumeaux(p,p+2)': crible[P + 2],
    'cousins(p,p+4)': crible[P + 4],
    'sexy(p,p+6)': crible[P + 6],
    'sophie(p,2p+1)': crible[2 * P + 1],
    'triplet(p,p+2,p+6)': crible[P + 2] & crible[P + 6],
    'triplet(p,p+4,p+6)': crible[P + 4] & crible[P + 6],
    'quadruplet(p,p+2,p+6,p+8)': crible[P + 2] & crible[P + 6] & crible[P + 8],
    'triplet(p,p+2,p+4)': crible[P + 2] & crible[P + 4],
}
lignes = {}
for ligne in open(R + 'familles_1e11.txt'):
    if ligne.startswith('#') or ligne.startswith('MARCHE2'):
        continue
    mots = ligne.split()
    if len(mots) > 3 and mots[1].isdigit():
        lignes[mots[0]] = [int(x) for x in mots[1:]]
for nom, masque in membres.items():
    q = P[masque]
    comptes = [int(np.searchsorted(q, 10**k, 'right')) for k in range(1, 9)]
    verifie(lignes.get(nom, [])[:8] == comptes, f'{nom} : {comptes} contre {lignes.get(nom, [])[:8]}')
    print(f'  {nom:28s} jusqu\'à 10^8 : {comptes[-1]:>9d}   (10^11 : {lignes[nom][-1]})')

# ---------------------------------------------------------------------------------------------------
print('2. Marches p² → q² jusqu\'à q² ≤ 10^8')
premiers_marches = P[P <= 10**4 + 100]
lus = {}
for ligne in open(R + 'marches_familles.txt'):
    a, b, t, c, s = map(int, ligne.split())
    lus[a] = (b, t, c, s)
nbm = 0
X_h = {h: P[crible[P + h]] for h in (2, 4, 6)}
for j in range(len(premiers_marches) - 1):
    p, q = int(premiers_marches[j]), int(premiers_marches[j + 1])
    if q * q > 10**8:
        break
    lo, hi = p * p, q * q
    trouve = [int(np.searchsorted(X_h[h], hi - h, 'left') - np.searchsorted(X_h[h], lo, 'right')) for h in (2, 4, 6)]
    verifie(lus.get(p) == (q, *trouve), f'marche {p}² → {q}² : {trouve} contre {lus.get(p)}')
    nbm += 1
print(f'  {nbm} marches comparées (de 3² à 9 973² → 10 007²), et la marche de 2 : {lus.get(2)}')
verifie(lus.get(2) == (3, 1, 0, 0), 'marche de 2')

# ---------------------------------------------------------------------------------------------------
print('3. Polynômes par la poussière, n ≤ 10^7')
NN = 10**7
premiers_q = np.nonzero(crible[:NN + 3])[0]


def racine_mod(a, q):
    """racine carrée de a modulo le premier impair q (Tonelli–Shanks), a résidu quadratique"""
    a %= q
    if a == 0:
        return 0
    if q % 4 == 3:
        return pow(a, (q + 1) // 4, q)
    s, d = 0, q - 1
    while d % 2 == 0:
        d //= 2
        s += 1
    z = 2
    while pow(z, (q - 1) // 2, q) != q - 1:
        z += 1
    m, c, t, r = s, pow(z, d, q), pow(a, d, q), pow(a, (d + 1) // 2, q)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % q
            i += 1
        b = pow(c, 1 << (m - i - 1), q)
        m, c, t, r = i, b * b % q, t * b * b % q, r * b % q
    return r


def survivants(f, racines):
    vivant = np.ones(NN + 1, dtype=bool)
    vivant[0] = False
    for q, rs in racines:
        for r in rs:
            debut = r if f(r) > q else r + q          # la valeur égale au gardien est un premier : on la garde
            vivant[debut::q] = False
    return vivant


rac1 = [(2, [1])]
for q in premiers_q[1:]:
    q = int(q)
    if q % 4 == 1:
        r = racine_mod(q - 1, q)
        rac1.append((q, [r, q - r]))
rac2 = []
for q in premiers_q[1:]:
    q = int(q)
    if q == 163:
        rac2.append((q, [81]))
    elif pow((-163) % q, (q - 1) // 2, q) == 1:
        s = racine_mod(-163, q)
        i2 = (q + 1) // 2
        rac2.append((q, sorted({(-1 + s) * i2 % q, (-1 - s) * i2 % q})))
v1 = survivants(lambda n: n * n + 1, rac1)
v2 = survivants(lambda n: n * n + n + 41, rac2)
lus = {}
for ligne in open(R + 'polynomes_1e8.txt'):
    if not ligne.startswith('#'):
        b, a1, a2 = map(int, ligne.split())
        lus[b] = (a1, a2)
for k in range(1, 8):
    c1, c2 = int(v1[1:10**k].sum()), int(v2[1:10**k].sum())          # n < 10^k, comme polynomes.c
    verifie(lus.get(10**k) == (c1, c2), f'polynômes n < 10^{k} : {(c1, c2)} contre {lus.get(10**k)}')
print(f'  n < 10^7 : n² + 1 premier {c1}, n² + n + 41 premier {c2} (Miller–Rabin : {lus[10**7]})')
for n in (1, 2, 4, 6, 10, 14, 16, 20, 24, 26):
    verifie(v1[n] == miller_rabin(n * n + 1), f'n² + 1, n = {n}')
for n in (1, 39, 40, 41, 80, 81):
    verifie(v2[n] == miller_rabin(n * n + n + 41), f'n² + n + 41, n = {n}')

# ---------------------------------------------------------------------------------------------------
print('4. Colonnes ouvertes et théorème chinois')
FAM = {
    'jumeaux': [lambda n: n, lambda n: n + 2], 'cousins': [lambda n: n, lambda n: n + 4],
    'sexy': [lambda n: n, lambda n: n + 6], 'sophie': [lambda n: n, lambda n: 2 * n + 1],
    'triplet_026': [lambda n: n, lambda n: n + 2, lambda n: n + 6],
    'triplet_046': [lambda n: n, lambda n: n + 4, lambda n: n + 6],
    'quadruplet': [lambda n: n, lambda n: n + 2, lambda n: n + 6, lambda n: n + 8],
    'triplet_024': [lambda n: n, lambda n: n + 2, lambda n: n + 4],
    'n2+1': [lambda n: n * n + 1], 'euler41': [lambda n: n * n + n + 41], 'n2+n+2': [lambda n: n * n + n + 2],
}
col = json.load(open(R + 'familles_colonnes.json'))
for nom, F in FAM.items():
    nu = {p: sum(1 for r in range(p) if any(f(r) % p == 0 for f in F)) for p in (2, 3, 5, 7, 11)}
    prod = {N: math.prod(p - nu[p] for p in nu if N % p == 0) for N in (6, 30, 210, 2310)}
    direct30 = [r for r in range(30) if all(f(r) % p for f in F for p in (2, 3, 5))]
    c = col[nom]
    verifie(c['n30'] == prod[30] == len(direct30) and c['c30'] == direct30, f'{nom} MS-30')
    verifie(c['n210'] == prod[210] and c['n2310'] == prod[2310] and len(c['c6']) == prod[6], f'{nom} MS-210, MS-2310')
    verifie({int(k): v for k, v in c['nu'].items() if int(k) in nu} == nu, f'{nom} ν(p)')
    et = [n for n in range(-100, 101) if all(abs(f(n)) == 1 for f in F)]
    verifie(c['eternels'] == et, f'{nom} entiers éternels')
    print(f'  {nom:12s} colonnes MS-6/30/210/2310 : {prod[6]}, {prod[30]}, {prod[210]}, {prod[2310]} ; éternels {et}')

# ---------------------------------------------------------------------------------------------------
print('5. Constantes')
C = json.load(open(R + 'constantes.json'))
connues = {'jumeaux': 1.3203236316937391, 'triplet_026': 2.858248595719, 'quadruplet': 4.151180863,
           'n2+1': 1.3728134628}
for nom, v in connues.items():
    verifie(abs(C[nom] / v - 1) < 1e-8, f'constante {nom} : {C[nom]} contre {v}')
verifie(C['cousins'] == C['jumeaux'] == C['sophie'] and C['triplet_046'] == C['triplet_026'], 'constantes égales')
verifie(abs(C['sexy'] - 2 * C['jumeaux']) < 1e-12, 'sexy = 2 × jumeaux')
# n² + n + 41 : produit direct, lent (convergence en 1/√q), jusqu'à 2·10^8
q = np.nonzero(crible)[0][1:].astype(np.float64)
qi = q.astype(np.int64)
e = (qi - 1) // 2
# symbole de Legendre (−163 | q) par le critère d'Euler, vectorisé par exponentiation rapide modulaire
base = (-163) % qi
res = np.ones(len(q), dtype=np.int64)
b = base.copy()
while e.any():
    m = (e & 1) == 1
    res[m] = (res[m] * b[m]) % qi[m]
    b = (b * b) % qi
    e >>= 1
chi = np.where(res == 1, 1.0, np.where(res == 0, 0.0, -1.0))
direct = 2.0 * math.exp(float(np.sum(np.log1p(-(1 + chi) / q) - np.log1p(-1 / q))))
verifie(abs(direct / C['euler41'] - 1) < 2e-3, f'constante n² + n + 41 : produit direct {direct:.5f} contre {C["euler41"]:.5f}')
print(f'  2C2 = {C["jumeaux"]:.10f} ; triplets {C["triplet_026"]:.10f} ; quadruplets {C["quadruplet"]:.10f}')
print(f'  n² + 1 : {C["n2+1"]:.10f} ; n² + n + 41 : {C["euler41"]:.6f} (produit direct jusqu\'à 2·10^8 : {direct:.6f})')

# ---------------------------------------------------------------------------------------------------
print('6. Exposants')
E = json.load(open(R + 'expo.json'))
fermat = {5: 641, 6: 274177, 7: 59649589127497217, 8: 1238926361552897, 9: 2424833, 10: 45592577, 11: 319489,
          12: 114689, 13: 2710954639361, 15: 1214251009, 16: 825753601, 17: 31065037602817, 18: 13631489,
          19: 70525124609, 21: 4485296422913, 23: 167772161}
for k, f in fermat.items():
    verifie(pow(2, 1 << k, f) == f - 1 and miller_rabin(f), f'facteur {f} de F_{k}')
    verifie((f - 1) % (1 << (k + 2)) == 0, f'{f} ≡ 1 mod 2^{k + 2}')
for k in range(5):
    verifie(miller_rabin((1 << (1 << k)) + 1), f'F_{k} premier')
mersenne_premiers = {2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127}
petits = [int(x) for x in np.nonzero(crible[:10**7])[0]]
for p in [x for x in petits if x <= 113]:
    M = (1 << p) - 1
    lu = E['plus_petit_facteur_Mp'].get(str(p))
    if p in mersenne_premiers:
        verifie(lu == str(M) and miller_rabin(M), f'M_{p} premier')
        continue
    if lu is None:
        continue
    f = int(lu)
    verifie(M % f == 0 and miller_rabin(f), f'{f} divise M_{p}')
    plus_petit = next((x for x in petits if x < f and M % x == 0), None)
    verifie(plus_petit is None, f'M_{p} : facteur {plus_petit} plus petit que {f}')
    if f > 10**7:      # entre 10^7 et f, les seuls candidats sont q = 2kp + 1
        verifie(all(M % x for x in range(2 * p * (10**7 // (2 * p)) + 1, f, 2 * p) if x > 10**7), f'M_{p} au-delà de 10^7')
for n in range(2, 65):
    M = (1 << n) - 1
    g = next((x for x in petits if M % x == 0), None)
    if g is None and miller_rabin(M):
        g = M
    lu = E['gardien_exposant'].get(str(n))
    verifie(lu is not None and int(lu) == g, f'gardien de l\'exposant {n} : {g} contre {lu}')
for nom, k, sg, Q, L in (('Sierpiński 78557', 78557, 1, [3, 5, 7, 13, 19, 37, 73], 36),
                         ('Riesel 509203', 509203, -1, [3, 5, 7, 13, 17, 241], 24)):
    verifie(all(pow(2, L, q) == 1 for q in Q), f'{nom} : cycle {L}')
    couvre = lambda S: all(any((k * pow(2, n, q) + sg) % q == 0 for q in S) for n in range(L))
    verifie(couvre(Q), f'{nom} : recouvrement')
    verifie(not any(couvre(S) for r in range(1, len(Q)) for S in combinations(Q, r)), f'{nom} : minimalité')
    print(f'  {nom} : {len(Q)} gardiens, cycle {L}, recouvrement complet et minimal')
print('  facteurs de Fermat, plus petits facteurs de M_p (p ≤ 113), gardiens des exposants 2 à 64 : vérifiés')

# ---------------------------------------------------------------------------------------------------
print('7. Loi de Mersenne')
EXP = [2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279, 2203, 2281, 3217, 4253, 4423, 9689, 9941,
       11213, 19937, 21701, 23209, 44497, 86243, 110503, 132049, 216091, 756839, 859433, 1257787, 1398269,
       2976221, 3021377, 6972593, 13466917, 20996011, 24036583, 25964951, 30402457, 32582657, 37156667,
       42643801, 43112609, 57885161, 74207281, 77232917, 82589933, 136279841]
eg = math.exp(0.57721566490153286)
pp = np.nonzero(crible[:140_000_001])[0]
pf = pp.astype(np.float64)
lpw = np.where(pp % 4 == 1, eg * np.log(6 * pf), eg * np.log(2 * pf)) / (pf * math.log(2))
gil = 2 * np.log(2 * pf) / (pf * math.log(2))
lpw[0] = gil[0] = 1.0
cl, cg = np.cumsum(lpw), np.cumsum(gil)
M = json.load(open(R + 'mersenne.json'))
for y, n, a, brut, g in M['rows']:
    i = int(np.searchsorted(pp, y, 'right')) - 1
    verifie(n == sum(e <= y for e in EXP) and abs(round(float(cl[i]), 1) - a) < 1e-9 and abs(round(float(cg[i]), 1) - g) < 1e-9
            and abs(round(eg / math.log(2) * math.log(y), 1) - brut) < 1e-9, f'Mersenne y = {y}')
print(f'  y = 82 589 933 : 51 connus, LPW {cl[int(np.searchsorted(pp, 82589933, "right")) - 1]:.1f}, '
      f'Gillies {cg[int(np.searchsorted(pp, 82589933, "right")) - 1]:.1f}')

# ---------------------------------------------------------------------------------------------------
print()
print(f'BILAN : {nb} contrôles, {len(echecs)} échec(s)')
sys.exit(1 if echecs else 0)

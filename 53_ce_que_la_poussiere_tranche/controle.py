#!/usr/bin/env python3
"""
controle.py — contrôles indépendants de l'encart de la partie 7 (ce que la poussière tranche).

1. Tiroirs de Sophie Germain jusqu'à 10^6 : Miller–Rabin en Python, comparé à resultats/tiroirs_1e9.txt.
2. Premiers sans un chiffre donné jusqu'à 10^8 : crible numpy, comparé au même fichier.
3. Prévisions des chiffres : somme de 1/ln n recalculée par numpy jusqu'à 10^7.
4. Colonnes d'Euclide : énumération jusqu'au MS-30030, et les colonnes de signes du MS-30 et du MS-210.
5. Machine d'Euclide : listes connues des premiers primoriaux (OEIS A014545, A057704) jusqu'à p = 2 000.
6. Croisements : jumeaux et progressions de trois premiers ont la même densité relative à chaque gardien.
7. Constantes des tiroirs : formule fermée contre produit direct des densités locales.
Usage : python3 controle.py      (une minute environ)
"""
import json
import math
import sys
from fractions import Fraction

import numpy as np

R = 'resultats/'
echecs, nb = [], 0


def verifie(cond, msg):
    global nb
    nb += 1
    if not cond:
        echecs.append(msg)
        print('  ÉCHEC :', msg)


def miller_rabin(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):          # déterministe sous 3,4·10^14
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


lu = {}
for l in open(R + 'tiroirs_1e9.txt'):
    if not l.startswith('#'):
        m = l.split()
        lu[(m[0], int(m[1]))] = [float(x) if m[0] == 'somme' else int(x) for x in m[2:]]

# ---------------------------------------------------------------------------------------------------------
print('1. Tiroirs de Sophie Germain jusqu\'à 10^6 (Miller–Rabin en Python)')
N = 10**8
crible = np.ones(N + 1, dtype=bool)
crible[:2] = False
crible[4::2] = False
for i in range(3, math.isqrt(N) + 1, 2):
    if crible[i]:
        crible[i * i::2 * i] = False
P = np.nonzero(crible)[0]
p6 = [int(p) for p in P[P < 10**6]]
for d in range(1, 13):
    ok = [p for p in p6 if miller_rabin((p + 1) * 2**d - 1)]
    comptes = [sum(1 for p in ok if p < 10**k) for k in range(1, 7)]
    verifie(lu[('tiroir', d)][:6] == comptes, f'tiroir {d} : {comptes} contre {lu[("tiroir", d)][:6]}')
print(f'  12 tiroirs comparés jusqu\'à 10^6 ; tiroir 1 (Sophie Germain) : {lu[("tiroir", 1)][:6]}')

# ---------------------------------------------------------------------------------------------------------
print('2. Premiers sans un chiffre donné jusqu\'à 10^8 (crible numpy)')
chiffres = np.zeros((10, len(P)), dtype=bool)
x = P.copy()
while x.any():
    for a in range(10):
        chiffres[a] |= (x % 10 == a) & (x > 0)
    x //= 10
for a in range(10):
    q = P[~chiffres[a]]
    comptes = [int(np.searchsorted(q, 10**k)) for k in range(1, 9)]
    verifie(lu[('chiffre', a)][:8] == comptes, f'chiffre {a} : {comptes} contre {lu[("chiffre", a)][:8]}')
print(f'  dix chiffres comparés jusqu\'à 10^8 ; sans 7 : {int(np.searchsorted(P[~chiffres[7]], 10**8))} premiers')

# ---------------------------------------------------------------------------------------------------------
print('3. Prévisions des chiffres : somme de 1/ln n jusqu\'à 10^7')
n = np.arange(2, 10**7, dtype=np.int64)
pres = np.zeros((10, len(n)), dtype=bool)
x = n.copy()
while x.any():
    for a in range(10):
        pres[a] |= (x % 10 == a) & (x > 0)
    x //= 10
inv = 1.0 / np.log(n.astype(np.float64))
for a in range(10):
    for k in range(1, 8):
        s = float(inv[(~pres[a]) & (n < 10**k)].sum())
        verifie(abs(s - lu[('somme', a)][k - 1]) < 1e-6 * s + 1e-3, f'somme {a}, 10^{k} : {s} contre {lu[("somme", a)][k - 1]}')
print('  sommes vérifiées pour les dix chiffres jusqu\'à 10^7')

# ---------------------------------------------------------------------------------------------------------
print('4. Colonnes d\'Euclide')
E = json.load(open(R + 'euclide.json'))
prem = [2, 3, 5, 7, 11, 13]
Nk = 1
for k, p in enumerate(prem, 1):
    Nk *= p
    if k >= 2:
        eu = [a for a in range(1, Nk) if math.gcd(a, Nk) == 1 and pow(a, 2, Nk) == 1]
        signes = [a for a in range(1, Nk) if math.gcd(a, Nk) == 1 and all(a % q in (1, q - 1) for q in prem[1:k])]
        verifie(eu == signes and len(eu) == 2 ** (k - 1), f'MS-{Nk} : colonnes d\'Euclide')
verifie(E['ms30_euclide'] == [1, 11, 19, 29] and E['ms30_dirichlet'] == [7, 13, 17, 23], 'MS-30')
verifie(E['ms210_euclide'] == [1, 29, 41, 71, 139, 169, 181, 209], 'MS-210')
print('  colonnes d\'Euclide = colonnes de signes, 2^(k−1) colonnes, du MS-6 au MS-30030')

# ---------------------------------------------------------------------------------------------------------
print('5. Machine d\'Euclide (premiers primoriaux)')
M = json.load(open(R + 'machine.json'))
verifie(M['plus'] == [2, 3, 5, 7, 11, 31, 379, 1019, 1021], f'p# + 1 premier : {M["plus"]}')
verifie(M['moins'] == [3, 5, 11, 13, 41, 89, 317, 337, 991, 1873], f'p# − 1 premier : {M["moins"]}')
verifie(M['jumeaux'] == [3, 5, 11] and M['sophie'] == [3, 5], 'paires jumelles et de Sophie Germain')
print('  listes conformes à OEIS A014545 et A057704 jusqu\'à p = 2 000 ; paires jumelles pour p = 3, 5, 11')

# ---------------------------------------------------------------------------------------------------------
print('6. Croisements : jumeaux et progressions de trois premiers')
for p in [int(q) for q in P[P < 400]]:
    v1 = sum(1 for m in range(p) if m % p and (m + 2) % p)
    v2 = sum(1 for a in range(p) for b in range(p) if a % p and (a + b) % p and (a + 2 * b) % p)
    verifie(Fraction(v1, p) / Fraction(p - 1, p) ** 2 == Fraction(v2, p * p) / Fraction(p - 1, p) ** 3, f'gardien {p}')
print('  densités relatives égales à chaque gardien jusqu\'à 397 : même constante 2C2')

# ---------------------------------------------------------------------------------------------------------
print('7. Constantes des tiroirs')
T = json.load(open(R + 'tiroirs.json'))
for r in T['tiroirs']:
    verifie(abs(r['S'] / r['Sdirect'] - 1) < 2e-5, f'tiroir {r["d"]} : constante {r["S"]} contre {r["Sdirect"]}')
    verifie(abs(r['rapport'] - 1) < 1e-3, f'tiroir {r["d"]} : rapport {r["rapport"]}')
for c in T['chiffres']:
    verifie(abs(c['lignes'][-1][3] - 1) < 3e-4, f'chiffre {c["a"]} : rapport {c["lignes"][-1][3]}')
print('  formule fermée = produit direct ; rapports mesurés / prévus à 0,1 % (tiroirs) et 0,03 % (chiffres)')

print()
print(f'BILAN : {nb} contrôles, {len(echecs)} échec(s)')
sys.exit(1 if echecs else 0)

#!/usr/bin/env python3
"""
analyse.py — théorème N et chiffres manquants : comparaison des comptes de tiroirs_chiffres à leurs prévisions.
Tiroir d : constante S_d = 2C2 · ∏ (q − 1)/(q − 2) sur les premiers q qui divisent 2^d − 1 (vérifiée par le produit
direct des densités locales jusqu'à 10^5), prévision S_d ∫ dt / (ln t · ln(2^d (t + 1) − 1)).
Chiffres : prévision κ · Σ 1/ln n sur les n sans le chiffre a, κ = 5/6 si a ∈ {1, 3, 7, 9}, 10/9 sinon.
Usage : python3 analyse.py resultats/tiroirs_1e9.txt
"""
import json
import math
import sys

import mpmath as mp
from sympy import factorint, primerange

mp.mp.dps = 20
C2x2 = 1.3203236316937391
fichier = sys.argv[1] if len(sys.argv) > 1 else 'resultats/tiroirs_1e9.txt'
lignes = [l.split() for l in open(fichier) if not l.startswith('#')]
tir = {int(l[1]): [int(x) for x in l[2:]] for l in lignes if l[0] == 'tiroir'}
chi = {int(l[1]): [int(x) for x in l[2:]] for l in lignes if l[0] == 'chiffre'}
som = {int(l[1]): [float(x) for x in l[2:]] for l in lignes if l[0] == 'somme'}
K = len(tir[1])
X = 10 ** K
Q = list(primerange(2, 100000))
res = {'X': X, 'tiroirs': [], 'chiffres': []}
for d in sorted(tir):
    facteurs = factorint(2 ** d - 1)
    S = C2x2 * math.prod((q - 1) / (q - 2) for q in facteurs)
    # produit direct : ν(2) = 1 ; au gardien q impair, les deux formes s'annulent au même reste si q | 2^d − 1
    direct = 2.0
    for q in Q[1:]:
        nu = 1 if (2 ** d - 1) % q == 0 else 2
        if q < 3000:        # contrôle de ν par énumération des restes
            assert nu == len({r for r in range(q) if r % q == 0 or ((2 ** d) * (r + 1) - 1) % q == 0})
        direct *= (1 - nu / q) / (1 - 1 / q) ** 2
    I = mp.quad(lambda t: 1 / (mp.log(t) * mp.log(2 ** d * (t + 1) - 1)), [2, 10, 100, 1e4, 1e6, 1e8, X])
    prev = S * float(I)
    m = tir[d][-1]
    res['tiroirs'].append(dict(d=d, facteurs=str(2 ** d - 1), S=S, Sdirect=direct, mesure=m, prevu=prev, rapport=m / prev))
    print(f"d = {d:2d} : 2^d − 1 = {2 ** d - 1:5d} ; S = {S:.4f} (produit direct {direct:.4f}) ; "
          f"p < 10^{K} : {m:>9d} comptés, {prev:12.0f} prévus ; rapport {m / prev:.5f}")
for a in sorted(chi):
    kappa = 5 / 6 if a in (1, 3, 7, 9) else 10 / 9
    rows = [(10 ** (k + 1), chi[a][k], kappa * som[a][k], chi[a][k] / (kappa * som[a][k])) for k in range(K)]
    res['chiffres'].append(dict(a=a, kappa=kappa, lignes=rows))
    print(f"chiffre {a} : κ = {kappa:.4f} ; p < 10^{K} : {chi[a][-1]} premiers, {kappa * som[a][-1]:.0f} prévus, "
          f"rapport {chi[a][-1] / (kappa * som[a][-1]):.5f}")
nA = sum(8 * 9 ** (L - 1) for L in range(1, K + 1))
print(f"entiers sans le chiffre 7 sous 10^{K} : {nA} = (10^{K})^{math.log(nA) / math.log(X):.4f} ; ln 9/ln 10 = {math.log(9) / math.log(10):.4f}")
res['entiers_sans_7'] = nA
json.dump(res, open('resultats/tiroirs.json', 'w'), indent=1)

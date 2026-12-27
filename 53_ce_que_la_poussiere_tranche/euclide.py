#!/usr/bin/env python3
"""
euclide.py — théorème L de l'encart de la partie 7 : la poussière d'Euclide.
Une colonne a du crible MS-N (N = 2·3·5···p_k) a une démonstration d'Euclide si et seulement si a² ≡ 1 (mod N)
(Schur 1912, Murty 1988), c'est-à-dire si a vaut ±1 modulo chaque gardien. On compte ces colonnes, on donne leurs
signes, la dimension au niveau k, et les deux exemples du MS-6 (règle des signes, norme d'Eisenstein).
Usage : python3 euclide.py
"""
import json
import math

from sympy import factorint, primerange


def signe(a, q):
    r = a % q
    return '+' if r == 1 else ('−' if r == q - 1 else f'±{min(r, q - r)}')


P = list(primerange(2, 40))
out = {'colonnes': []}
N = 1
for k, p in enumerate(P[:10], 1):
    N *= p
    if k < 2:
        continue
    phi = math.prod(q - 1 for q in P[:k])
    if N <= 30030:
        eu = [a for a in range(1, N) if math.gcd(a, N) == 1 and a * a % N == 1]
        assert len(eu) == 2 ** (k - 1)
    ligne = dict(k=k, p=p, N=N, phi=phi, euclide=2 ** (k - 1), part=2 ** (k - 1) / phi,
                 dimension_niveau=math.log(2 ** (k - 1)) / math.log(N))
    out['colonnes'].append(ligne)
    print(f"MS-{N:<11d} {2 ** (k - 1):4d} colonnes d'Euclide sur {phi:>10d}  (part {2 ** (k - 1) / phi:.6f}) ;"
          f" ln 2^(k-1) / ln N = {ligne['dimension_niveau']:.3f}")
for N, gardiens in ((30, (3, 5)), (210, (3, 5, 7))):
    eu = [a for a in range(1, N) if math.gcd(a, N) == 1 and a * a % N == 1]
    di = [a for a in range(1, N) if math.gcd(a, N) == 1 and a * a % N != 1]
    out[f'ms{N}_euclide'] = eu
    out[f'ms{N}_dirichlet'] = di
    print(f"MS-{N} : colonnes d'Euclide {eu}")
    print('   signes :', {a: ''.join(signe(a, q) for q in gardiens) for a in eu})
    if N == 30:
        print('   colonnes de Dirichlet :', {a: ' '.join(signe(a, q) for q in gardiens) for a in di})
e1, e2 = 6 * 5 * 11 - 1, (2 * 7 * 13) ** 2 + 3
f1, f2 = factorint(e1), factorint(e2)
print(f"rayon − : 6·5·11 − 1 = {e1} = {f1} ; rayon + : (2·7·13)² + 3 = {e2} = {f2}")
assert all(q % 6 == 5 for q in f1 if q == 47) and all(q % 6 == 1 for q in f2)
out['exemples'] = {str(e1): {str(q): v for q, v in f1.items()}, str(e2): {str(q): v for q, v in f2.items()}}
json.dump(out, open('resultats/euclide.json', 'w'), ensure_ascii=False, indent=1)

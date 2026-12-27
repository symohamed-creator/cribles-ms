#!/usr/bin/env python3
"""
croisements.py — théorème M de l'encart de la partie 7 : croisements et parallèles.
Au gardien p, les jumeaux (n, n + 2) interdisent deux points du cercle des restes ; les progressions de trois
premiers (a, a + b, a + 2b) interdisent trois droites du carré (Z/pZ)², qui se croisent en (0, 0). On compte les
cases vivantes et l'on vérifie que les densités relatives sont égales gardien par gardien : même constante 2C2.
Usage : python3 croisements.py
"""
import json
from fractions import Fraction

from sympy import primerange

res = []
for p in primerange(2, 200):
    vivants_1 = sum(1 for n in range(p) if n % p and (n + 2) % p)
    vivants_2 = sum(1 for a in range(p) for b in range(p) if a % p and (a + b) % p and (a + 2 * b) % p)
    d1 = Fraction(vivants_1, p) / Fraction(p - 1, p) ** 2
    d2 = Fraction(vivants_2, p * p) / Fraction(p - 1, p) ** 3
    assert d1 == d2, p
    if p > 2:
        assert vivants_2 == (p - 1) * (p - 2) and d1 == Fraction(p * (p - 2), (p - 1) ** 2)
    res.append((p, vivants_1, vivants_2, str(d1)))
for p, v1, v2, d in res[:6]:
    print(f"gardien {p:3d} : jumeaux {v1}/{p}, progressions {v2}/{p * p}, densité relative commune {d}")
print("densités relatives égales pour tous les gardiens jusqu'à 199 : vérifié")
json.dump(res, open('resultats/croisements.json', 'w'), indent=1)

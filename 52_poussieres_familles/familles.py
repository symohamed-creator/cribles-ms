# Poussières des familles polynomiales : ν(p), colonnes ouvertes, longueurs, constantes, entiers éternels
import math, json
from math import gcd
from functools import reduce
from sympy import primerange, legendre_symbol
import mpmath as mp

FAM = {
 'jumeaux':      [lambda n: n, lambda n: n + 2],
 'cousins':      [lambda n: n, lambda n: n + 4],
 'sexy':         [lambda n: n, lambda n: n + 6],
 'sophie':       [lambda n: n, lambda n: 2*n + 1],
 'triplet_026':  [lambda n: n, lambda n: n + 2, lambda n: n + 6],
 'triplet_046':  [lambda n: n, lambda n: n + 4, lambda n: n + 6],
 'quadruplet':   [lambda n: n, lambda n: n + 2, lambda n: n + 6, lambda n: n + 8],
 'triplet_024':  [lambda n: n, lambda n: n + 2, lambda n: n + 4],
 'n2+1':         [lambda n: n*n + 1],
 'euler41':      [lambda n: n*n + n + 41],
 'n2+n+2':       [lambda n: n*n + n + 2],
}
def nu(F, p):
    return sum(1 for r in range(p) if any(f(r) % p == 0 for f in F))
def colonnes(F, N):
    ps = [p for p in primerange(2, N + 1) if N % p == 0]
    return [r for r in range(N) if all(all(f(r) % p for f in F) for p in ps)]
res = {}
for nom, F in FAM.items():
    k = len(F)
    nus = {p: nu(F, p) for p in (2, 3, 5, 7, 11, 13)}
    c30, c210, c2310 = colonnes(F, 30), colonnes(F, 210), colonnes(F, 2310)
    c6 = colonnes(F, 6)
    # longueurs de la poussière par niveau
    L = []; Lk = 1.0; N = 1
    for p in primerange(2, 30):
        Lk *= 1 - nu(F, p) / p; N *= p; L.append((p, Lk))
    # eternels : n avec chaque f(n) = ±1, n de -100 à 100
    et = [n for n in range(-100, 101) if all(abs(f(n)) == 1 for f in F)]
    res[nom] = dict(k=k, nu=nus, c6=c6, n30=len(c30), c30=c30, n210=len(c210), n2310=len(c2310), eternels=et)
    print(f"{nom:12s} k={k} ν={nus} MS-6 {c6}  MS-30 {len(c30):3d} {c30 if len(c30) <= 12 else ''}  MS-210 {len(c210)}  MS-2310 {len(c2310)}  éternels {et}")
json.dump(res, open('resultats/familles_colonnes.json', 'w'), ensure_ascii=False, indent=1)

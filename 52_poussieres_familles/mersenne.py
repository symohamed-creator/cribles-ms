import numpy as np, math, json
EXP = [2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279, 2203, 2281, 3217, 4253, 4423, 9689, 9941, 11213,
       19937, 21701, 23209, 44497, 86243, 110503, 132049, 216091, 756839, 859433, 1257787, 1398269, 2976221, 3021377,
       6972593, 13466917, 20996011, 24036583, 25964951, 30402457, 32582657, 37156667, 42643801, 43112609, 57885161,
       74207281, 77232917, 82589933, 136279841]
assert len(EXP) == 52
eg = math.exp(0.5772156649015329)
Y = 140_000_000
s = np.ones(Y + 1, bool); s[:2] = False
for i in range(2, int(Y**.5) + 1):
    if s[i]: s[i*i::i] = False
p = np.nonzero(s)[0].astype(np.float64)
a = np.where(p % 4 == 1, 6.0, 2.0)
lpw = eg * np.log(a * p) / (p * math.log(2))
gil = 2 * np.log(2 * p) / (p * math.log(2))
lpw[0] = gil[0] = 1.0     # p = 2 : M_2 = 3 premier (la formule ne vaut pas pour les tout petits p)
clpw, cgil = np.cumsum(lpw), np.cumsum(gil)
rows = []
for y in [100, 1000, 10**4, 10**5, 10**6, 10**7, 10**8, 82589933, 136279841]:
    i = np.searchsorted(p, y, 'right') - 1
    n = sum(1 for e in EXP if e <= y)
    rows.append((y, n, round(float(clpw[i]), 1), round(eg / math.log(2) * math.log(y), 1), round(float(cgil[i]), 1)))
    print(f"y = {y:>11d} : connus {n:2d} ; LPW (somme) {clpw[i]:6.1f} ; LPW (e^γ/ln 2) ln y {eg/math.log(2)*math.log(y):6.1f} ; Gillies (somme) {cgil[i]:6.1f}")
# par doublement
dbl = math.log2(82589933)
print("exposants <= 82589933 :", 51, " doublements :", round(dbl, 2), " par doublement :", round(51 / dbl, 3), " (e^γ =", round(eg, 3), ", Gillies 2)")
r = (136279841 / 2) ** (1 / 51)
print("rapport moyen de deux exposants consécutifs :", round(r, 4), " LPW 2^(e^-γ) =", round(2 ** (1 / eg), 4), " Gillies 2^(1/2) =", round(2 ** 0.5, 4))
print("défaut de Mertens 2e^-γ =", 2 / eg)
# Fermat : chances e^γ (k+2)/2^k
fk = {k: eg * (k + 2) / 2 ** k for k in range(5, 40)}
print("somme k>=5 :", sum(fk.values()), " somme k>=33 :", sum(v for k, v in fk.items() if k >= 33), "exact e^γ*36/2^32 =", eg * 36 / 2**32)
json.dump(dict(rows=rows, par_doublement=51 / dbl, rapport=r), open('resultats/mersenne.json', 'w'))

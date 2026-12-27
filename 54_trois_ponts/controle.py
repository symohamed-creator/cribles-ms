# -*- coding: utf-8 -*-
"""Les cribles MS, encart VI : contrôle indépendant des nombres de l'encart (trois ponts).
Chaque nombre cité est recalculé par un autre chemin que calcul.py (sympy, mpmath, formules fermées).
Usage : python3 controle.py   (après calcul.py ; une demi-minute)"""
import math, json, sys, os
from sympy import isprime, primerange, factorint, totient, primepi
import mpmath as mp

D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'resultats', 'calcul.json')))
ok = 0; ko = 0
def check(nom, cond):
    global ok, ko
    if cond: ok += 1
    else:
        ko += 1; print("ÉCHEC :", nom)

# ---------------------------------------------------------------- P
def carmichael(m):
    # exposant du groupe des colonnes vivantes, par la formule de Carmichael
    if m == 1: return 1
    lam = 1
    for p, e in factorint(m).items():
        if p == 2: l = 1 if e == 1 else (2 if e == 2 else 2 ** (e - 2))
        else: l = (p - 1) * p ** (e - 1)
        lam = lam * l // math.gcd(lam, l)
    return lam
check("une colonne ⟺ λ(m) | 2", [m for m in range(1, 10001) if 2 % carmichael(m) == 0] == D["une_colonne"] == [1, 2, 3, 4, 6, 8, 12, 24])
for r in D["roues"]:
    m = r["m"]
    check(f"φ({m})", int(totient(m)) == r["phi"])
    # nombre de solutions de a² ≡ 1 : produit sur les facteurs (2 par premier impair ; 1, 2, 4 pour 2, 4, 2^e)
    E = 1
    for p, e in factorint(m).items():
        E *= 2 if p > 2 else (1 if e == 1 else (2 if e == 2 else 4))
    check(f"E({m})", E == r["E"])
    check(f"C({m}) = φ/E", r["C"] == r["phi"] // E)
check("marches MS-30", D["marches30"] == [1, 19] and D["euclide30"] == [1, 11, 19, 29])
check("marches MS-210", D["marches210"] == sorted({a * a % 210 for a in range(1, 210) if math.gcd(a, 210) == 1}))
for m, (n, n1, part) in D["part_col1"].items():
    m = int(m)
    q = [p for p in primerange(2, 10 ** 7 + 1) if m % p]
    check(f"part col 1 roue {m}", len(q) == n and sum(1 for p in q if p * p % m == 1) == n1)
check("escalier MS-30", all((p * p % 30 == 1) == (p % 5 in (1, 4)) for p, _, _, _ in D["escalier30"]))

# ---------------------------------------------------------------- Q
for r in D["tabQ"]:
    l = r["l"]
    if l > 89: continue
    Mq = 2 ** l - 1
    g = min(factorint(Mq))
    check(f"gardien M_{l}", g == r["g"])
    c = 2 * l + 1 if l % 4 == 3 else 6 * l + 1
    check(f"colonne c_{l}", c == r["c"] and Mq % (8 * l) == c)
    check(f"colonne du gardien M_{l}", (g % (8 * l)) in (1, c) and ((g % (8 * l) == 1) == (r["col"] == 1)))
check("deux bouts : 2l+1 = M_l seulement pour 3", [l for l in primerange(3, 1000) if 2 * l + 1 == 2 ** l - 1] == [3])
check("deux bouts : 6l+1 = M_l seulement pour 5", [l for l in primerange(3, 1000) if 6 * l + 1 == 2 ** l - 1] == [5])
check("M37", 2 ** 37 - 1 == 223 * 616318177 and (2 ** 37 - 1 - 223) // 296 == 464320788 and 616318177 % 296 == 1
      and (616318177 - 1) // 296 == 2082156 and isprime(616318177))
check("M11", 2047 == 23 * 89 and (2047 - 23) // 88 == 23 and 89 % 88 == 1)
check("223 et 439 de la forme x²+27y²", 223 == 14 ** 2 + 27 and 439 == 14 ** 2 + 27 * 9)
check("M2879", isprime(2770265929) and pow(2, 2879, 2770265929) == 1 and (2770265929 - 1) % (2 * 2879) == 0)
check("M47 gardien 2351", min(factorint(2 ** 47 - 1)) == 2351)
check("M29", factorint(2 ** 29 - 1) == {233: 1, 1103: 1, 2089: 1})

# Euler, miroir et Gauss jusqu'à 10^7, par sympy.isprime et le critère du cube
n3 = ok3 = n1 = pl1 = gn = gd = 0
for l in primerange(5, 10 ** 7 + 1):
    q = 2 * l + 1
    if isprime(q):
        if l % 4 == 3:
            n3 += 1; ok3 += pow(2, l, q) == 1
        else:
            n1 += 1; pl1 += pow(2, l, q) == q - 1
    if l % 4 == 1 and isprime(6 * l + 1):
        q6 = 6 * l + 1
        gn += 1
        cube = pow(2, (q6 - 1) // 3, q6) == 1        # 2 est un cube (q ≡ 1 mod 3)
        div = pow(2, l, q6) == 1
        check(f"Gauss l={l}", cube == div) if l < 10 ** 5 else None
        gd += div
e = D["euler"]; g = D["gauss"]
check("Euler compte", (n3, ok3, n1, pl1) == (e["n3"], e["ok3"], e["n1"], e["plus1"]) and ok3 == n3 and pl1 == n1)
check("Gauss compte", (gn, gd) == (g["n"], g["divise"]) and g["forme_ok"] == g["forme_test"])

# prévisions : intégrales recalculées par mpmath
C2 = mp.mpf('0.66016181584686957392781211')
for c in D["comptes"]:
    X = c["X"]
    I2 = mp.quad(lambda t: 1 / (mp.log(t) * mp.log(2 * t + 1)), [2, 10, 100, 1e4, X])
    I6 = mp.quad(lambda t: 1 / (mp.log(t) * mp.log(6 * t + 1)), [2, 10, 100, 1e4, X])
    check(f"prévision Euler {X}", abs(float(C2 * I2) / c["prev_euler"] - 1) < 1e-4)
    check(f"prévision Gauss {X}", abs(float(2 * C2 / 3 * I6) / c["prev_gauss"] - 1) < 1e-4)
    e3 = sum(1 for l in primerange(5, X + 1) if l % 4 == 3 and isprime(2 * l + 1))
    check(f"compte Euler {X}", e3 == c["euler"])

# chaînes : énumération par les maillons, sans repérer les premiers maillons
verif = 0; echec = 0
for p in primerange(3, 10 ** 6):
    if isprime((p - 1) // 2) and (p - 1) // 2 >= 2: continue
    a = p
    while isprime(2 * a + 1):
        b = 2 * a + 1
        if a % 4 == 3 and a > 3:
            verif += 1; echec += pow(2, a, b) != 1
        a = b
# la chaîne qui part de 2 : 2 → 5 → 11 → 23 → 47
a = 2
while isprime(2 * a + 1):
    b = 2 * a + 1
    if a % 4 == 3 and a > 3: verif += 1; echec += pow(2, a, b) != 1
    a = b
check("chaînes", [verif, echec] == D["chaines_verif"] and echec == 0)
check("chaîne de 89", all(isprime(x) for x in (89, 179, 359, 719, 1439, 2879)) and not isprime(5759) and not isprime(44))

# exposants de Mersenne connus (52) : Sophie Germain et classe modulo 4
EXPO = [2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279, 2203, 2281, 3217, 4253, 4423, 9689, 9941,
        11213, 19937, 21701, 23209, 44497, 86243, 110503, 132049, 216091, 756839, 859433, 1257787, 1398269,
        2976221, 3021377, 6972593, 13466917, 20996011, 24036583, 25964951, 30402457, 32582657, 37156667,
        42643801, 43112609, 57885161, 74207281, 77232917, 82589933, 136279841]
sg = [l for l in EXPO if isprime(2 * l + 1)]
check("exposants SG", sg == D["mersenne_sg"] == [2, 3, 5, 89, 9689, 21701, 859433, 43112609])
check("exposants SG ≡ 1 mod 4 sauf 2, 3", all(l % 4 == 1 for l in sg if l > 3))
check("exposants après un premier", [l for l in EXPO if l > 2 and isprime((l - 1) // 2)] == [5, 7, 107])
check("7 et 107 derniers maillons", not isprime(15) and not isprime(215))

# ---------------------------------------------------------------- R
def T(x): return (3 * x + 1) // 2 if x % 2 else x // 2
for x in range(1, 2 * 10 ** 5, 2):
    v = (x + 1 & -(x + 1)).bit_length() - 1
    m = (x + 1) >> v
    y = x
    for _ in range(v): y = T(y)
    if y != 3 ** v * m - 1 or y % 2: check(f"montée {x}", False); break
else: check("loi de la montée", True)
for l in range(3, 200, 2):
    y = 2 ** l - 1
    for _ in range(l + 1): y = T(y)
    check(f"répunit {l}", y == (3 ** l - 1) // 2 and int("1" * l, 3) == y)
check("vol de 31", D["vol31"] == [31, 47, 71, 107, 161, 242, 121] and 121 == int("11111", 3) == 11 * 11)
check("vol de 2047", D["vol2047"][11] == 3 ** 11 - 1 and D["vol2047"][12] == 88573 == 23 * 3851 and isprime(3851))
check("R3(23)", (3 ** 23 - 1) // 2 == 47 * 1001523179 and isprime(1001523179))
check("R3(29)", factorint((3 ** 29 - 1) // 2) == {59: 1, 28537: 1, 20381027: 1})
check("59 divise 2^29 + 1", (2 ** 29 + 1) % 59 == 0 and (2 ** 29 - 1) % 59 != 0)
nsg = sum(1 for l in primerange(5, 10 ** 7 + 1) if isprime(2 * l + 1))
check("Sophie Germain 5..10^7", nsg == D["sg_R3"]["n"] == D["sg_R3"]["divise_R3"])
check("cycle de 3 = l", all(pow(3, l, 2 * l + 1) == 1 for l in primerange(5, 20000) if isprime(2 * l + 1)))
check("partenaires en colonnes 11 et 23", all((2 * l + 1) % 24 in (11, 23) for l in primerange(5, 10 ** 5) if isprime(2 * l + 1)))
check("colonne 23 ⟺ l ≡ 3 mod 4", all(((2 * l + 1) % 24 == 23) == (l % 4 == 3) for l in primerange(5, 10 ** 5) if isprime(2 * l + 1)))
tir = D["tiroirs"]["tiroirs"]
if tir: check("tiroirs repris de l'encart V", [t["mesure"] for t in tir[:3]] == [3308859, 6392963, 3715962])
for d in range(1, 6):
    # même m, d montées de plus : q + 1 = 2^d (p + 1)
    for p in (5, 11, 89, 1019):
        q = 2 ** d * (p + 1) - 1
        vp = (p + 1 & -(p + 1)).bit_length() - 1; vq = (q + 1 & -(q + 1)).bit_length() - 1
        check(f"tiroir {d} p={p}", vq == vp + d and (q + 1) >> vq == (p + 1) >> vp
              and 3 ** vq * ((q + 1) >> vq) - 1 + 1 == 3 ** d * (3 ** vp * ((p + 1) >> vp)))
check("T(-1) = -1", T(-1) == -1)

print(f"{ok} contrôles réussis, {ko} échecs")

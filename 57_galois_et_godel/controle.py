# -*- coding: utf-8 -*-
"""Encart IX : contrôles indépendants des calculs (autres méthodes que calcul.py, kw.c et selberg.c).
Usage : python3 controle.py (après python3 calcul.py) ; écrit resultats/controle.txt."""
import json, math, random, re, itertools
from math import gcd, isqrt
from sympy import (primerange, isprime, factorint, legendre_symbol, n_order, sqrt_mod, totient, divisors,
                   mobius, Poly, symbols, primepi)
from sympy.ntheory.modular import crt

D = json.load(open("resultats/calcul.json"))
ok = 0; ko = 0; log = []
def check(cond, msg):
    global ok, ko
    if cond: ok += 1
    else: ko += 1; log.append("ÉCHEC : " + msg)

random.seed(2026)
PR = list(primerange(2, 60))

# ---------------- X : groupes des colonnes (méthode : CRT et formule, sans liste des carrés)
for g in D["groupes"]:
    N, k = g["N"], g["k"]
    check(int(totient(N)) == g["phi"], f"phi({N})")
    check(g["euclide"] == 2 ** (k - 1), f"2-torsion MS-{N}")
    check(g["carres"] == g["phi"] // 2 ** (k - 1), f"carrés MS-{N}")
    check(g["produit"] == g["phi"], f"C·E = φ MS-{N}")
    check(math.prod(g["cycliques"]) == g["phi"], f"∏ C_(p−1) MS-{N}")
    # carrés de premiers (sympy, jusqu'à 10^6) : symboles de Legendre tous égaux à +1
    for p in primerange(PR[k - 1] + 1, 200000):
        r = p * p % N
        if not all(legendre_symbol(r % q, q) == 1 for q in PR[1:k]):
            check(False, f"p² hors des carrés MS-{N} p={p}"); break
    else:
        check(True, "")
check(D["ms30"]["ordre7"] == 4 and D["ms30"]["ordre11"] == 2, "ordres 7 et 11 modulo 30")
check(sorted(D["ms30"]["ligne1"] + D["ms30"]["ligne2"]) == [1, 7, 11, 13, 17, 19, 23, 29], "MS-30 = <7> × <11>")
check(all(r in (1, 19) for _, r in D["ms30"]["carres_premiers"]), "p² dans les colonnes 1 et 19 du MS-30")

# ---------------- X (b) : rayons et Eisenstein (Cornacchia avec sqrt_mod, sur des tirages)
P1 = [p for p in primerange(7, 10 ** 7) if p % 6 == 1]
check(len(P1) == D["eisenstein"]["premiers_rayon_plus"], "nombre de premiers du rayon +")
for p in random.sample(P1, 3000):
    r = sqrt_mod(-3, p)                       # r² ≡ −3 (mod p)
    a, b = p, r                               # Cornacchia pour x² + 3y² = p
    lim = isqrt(p)
    while b > lim: a, b = b, a % b
    y2 = (p - b * b) // 3
    check((p - b * b) % 3 == 0 and isqrt(y2) ** 2 == y2, f"Cornacchia p={p}")
check(all(((a * a - a * b + b * b) % 3) != 2 for a in range(3) for b in range(3)), "a² − ab + b² ≢ 2 (mod 3)")
check(D["eisenstein"]["r12"] and D["eisenstein"]["r0"], "douze écritures sur le rayon +, aucune sur le rayon −")

# ---------------- X (e), (f) : ce qu'une roue lit (autres méthodes : Euler, Legendre, sympy)
x = symbols("x")
def nu_sympy(expr, p): return len(Poly(expr, x, modulus=p).ground_roots())
P2 = list(primerange(5, 6000))
nu2 = {}; nu3 = {}; nu4 = {}
for p in P2:
    if p != 163: check(nu_sympy(x ** 2 + x + 41, p) == 1 + legendre_symbol(p % 163, 163), f"x²+x+41 réciprocité p={p}")
    nu2[p] = (1 if p % 3 == 2 else (3 if pow(2, (p - 1) // 3, p) == 1 else 0))
    if p > 5: check(nu_sympy(x ** 3 - 2, p) == nu2[p], f"x³−2 Euler p={p}")
    if p != 23: nu4[p] = nu_sympy(x ** 3 - x - 1, p)
    check(nu_sympy(x ** 2 + 1, p) == (2 if p % 4 == 1 else 0), f"x²+1 Fermat p={p}")
# aucune roue de largeur <= 300, ni 2310, ni 30030, ne lit x³ − 2 ni x³ − x − 1 (premiers < 6000 et < 10^6 pour Euler)
def lisible(nu, m):
    seen = {}
    for p, v in nu.items():
        if m % p == 0: continue
        a = p % m
        if seen.setdefault(a, v) != v: return False
    return True
check(not any(lisible(nu4, m) for m in range(1, 301)), "x³−x−1 : une roue <= 300 la lirait")
big = {p: (1 if p % 3 == 2 else (3 if pow(2, (p - 1) // 3, p) == 1 else 0)) for p in primerange(5, 10 ** 6)}
check(not any(lisible(big, m) for m in (6, 18, 54, 210, 2310, 30030)), "x³−2 : une roue MS la lirait")
check(lisible({p: (2 if p % 4 == 1 else 0) for p in P2}, 4), "x²+1 lue par la roue 4")
kwf = D["kronecker_weber"]["freq"]["x^3-2"]
n = kwf["n"]; f0, f1, f3 = kwf["nu"][0] / n, kwf["nu"][1] / n, kwf["nu"][3] / n
check(abs(f0 - 1 / 3) < 0.003 and abs(f1 - 1 / 2) < 0.003 and abs(f3 - 1 / 6) < 0.003, "Chebotarev S3 pour x³−2")
check(abs(kwf["moyenne"] - 1) < 0.002, "Burnside : moyenne de ν = 1")
check(D["kronecker_weber"]["rayon_plus_cube"][:8] == [31, 43, 109, 127, 157, 223, 229, 277], "OEIS A014752")

# ---------------- Mersenne : 6ℓ + 1 (ordre de 2 par sympy)
for l in primerange(5, 20000):
    if l % 4 == 1 and isprime(6 * l + 1):
        q = 6 * l + 1
        check((n_order(2, q) == l) == (pow(2, (q - 1) // 3, q) == 1), f"gardien 6ℓ+1, ℓ={l}")
check(D["mersenne_gardien"]["accord"] and D["mersenne_gardien"]["forme27"], "gardien ⟺ cube ⟺ x² + 27y²")

# ---------------- Y (a) : les fantômes (factorisation sympy)
corps = [n for m in range(6, 2401, 6) if isprime(m - 1) and isprime(m + 1)
         for n in range((m - 1) ** 2 + 1, (m + 1) ** 2) if not isprime(n) and len(factorint(n)) == 1]
check(corps == D["hasse"]["corps"], "puissances premières des marches jumelles")
check(D["hasse"]["totaux"]["marches"] == 71, "71 marches jumelles de centre <= 2400")
m25 = D["hasse"]["marche_25_49"]
check([int(k) for k, v in m25.items() if v == "corps"] == [27, 32], "27 et 32 dans la marche 5² → 7²")
check(sum(1 for v in m25.values() if v == "fantome") == 15, "15 fantômes dans la marche 5² → 7²")

# ---------------- Y (b) : orbites de F_9 et irréductibles de F_3 (énumération directe)
irr2 = [(1, b, c) for b in range(3) for c in range(3) if all((t * t + b * t + c) % 3 for t in range(3))]
pol = sorted(tuple(reversed(p)) for p in D["f9"]["polynomes"] if len(p) == 3)
check(pol == sorted(irr2), "orbites de taille 2 = irréductibles de degré 2 sur F_3")
for q in (2, 3, 4, 5, 7, 8, 9, 11, 13):
    for nn in range(1, 21):
        g = lambda d: sum(int(mobius(e)) * q ** (d // e) for e in divisors(d)) // d
        check(sum(d * g(d) for d in divisors(nn)) == q ** nn, f"Σ d π_q(d) = q^n q={q} n={nn}")
check(D["gauss"]["tout_ok"], "données de l'encart VIII")

# ---------------- Legendre : nombre de termes non nuls (factorisation directe pour 10^4, crible pour 10^6)
def termes(xx):
    r = isqrt(xx); c = 0
    lp = list(range(xx + 1)); sf = [True] * (xx + 1)
    for p in primerange(2, xx + 1):
        for mlt in range(p * p, xx + 1, p * p): sf[mlt] = False
    big = [0] * (xx + 1)
    for p in primerange(2, xx + 1):
        for mlt in range(p, xx + 1, p): big[mlt] = p
    return sum(1 for d in range(1, xx + 1) if sf[d] and (d == 1 or big[d] <= r))
check(termes(10 ** 4) == D["legendre_termes"][0]["non_nuls"], "termes non nuls, 10^4")
check(termes(10 ** 6) == D["legendre_termes"][1]["non_nuls"], "termes non nuls, 10^6")

# ---------------- ψ(x) (sympy)
psi6 = sum(math.log(p) * int(math.log(10 ** 6) / math.log(p) + 1e-12) for p in primerange(2, 10 ** 6 + 1))
check(abs(psi6 - D["psi"]["1000000"]["psi"]) < 1e-6 * 10 ** 6, "ψ(10^6)")

# ---------------- Z (a) : Gödel, β et 1729
c, M = crt([7, 13, 19], [1, 2, 3])
check(int(c) == D["godel"]["c"] and int(M) == 1729, "CRT pour le mot (1, 2, 3)")
check(23 % 2 == 1 and 23 % 3 == 2 and 23 % 5 == 3, "case 23 du MS-30")
for k in range(2, 9):                                    # lemme de Gödel : 1 + (i + 1)·m! deux à deux premiers entre eux
    mm = math.factorial(k)
    mods = [1 + (i + 1) * mm for i in range(k)]
    check(all(gcd(a, b) == 1 for a, b in itertools.combinations(mods, 2)), f"modules de Gödel k={k}")
check(all(isprime(p) for p in (7, 13, 19)) and all(1728 % (p - 1) == 0 for p in (7, 13, 19)), "Korselt pour 1729")

# ---------------- Z (c) : Selberg (factorisation sympy jusqu'à 10^5)
lam = lambda n: (-1) ** sum(factorint(n).values())
L5 = sum(lam(nn) for nn in range(1, 10 ** 5 + 1))
check(L5 == D["selberg"]["L"]["100000"], "L(10^5)")
X = 10 ** 5
for d in (2, 3, 6, 30):
    Ap = sum(1 + lam(nn) for nn in range(d, X + 1, d))
    Lxd = sum(lam(nn) for nn in range(1, X // d + 1))
    check(Ap == X // d + lam(d) * Lxd, f"A_d = X/d + λ(d) L(X/d), d={d}")
check(D["selberg"]["premiers_moins"] == 2 * 5761455, "2π(10^8)")
md = D["selberg"]["maxdev_d1000"]
check(md["nsf"] == 608 and max(md["plus"], md["moins"]) < 0.0034, "deux mondes à 0,34 % près pour d <= 1 000")

# ---------------- Z (g) : PRIMEGAME (entiers directs)
FR = [(17, 91), (78, 85), (19, 51), (23, 38), (29, 33), (77, 29), (95, 23), (77, 19), (1, 17), (11, 13), (13, 11),
      (15, 14), (15, 2), (55, 1)]
nv = 2; hits = []
for step in range(1, 12000):
    for a, b in FR:
        if nv * a % b == 0: nv = nv * a // b; break
    if nv & (nv - 1) == 0: hits.append([nv.bit_length() - 1, step])
check(hits == [list(h) for h in D["primegame"]["puissances"][:len(hits)]], "PRIMEGAME par les entiers")
check(D["primegame"]["tous_premiers"] and D["primegame"]["dans_l_ordre"], "PRIMEGAME : premiers dans l'ordre")

txt = f"{ok} contrôles réussis, {ko} échecs\n" + "\n".join(log)
open("resultats/controle.txt", "w").write(txt + "\n")
print(txt)

# -*- coding: utf-8 -*-
"""Les cribles MS, encart VIII : contrôle indépendant des nombres de l'encart (après calcul.py).
Usage : python3 controle8.py   (une à deux minutes)"""
import math, json, os, random, itertools
import mpmath as mp
from sympy import divisors, mobius, Poly, symbols, discriminant
from sympy.polys.galoistools import gf_irreducible_p, gf_sqf_p, gf_factor_sqf
from sympy.polys.domains import ZZ

ICI = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(ICI, 'resultats', 'calcul.json')))
ok = ko = 0
def check(nom, cond):
    global ok, ko
    if cond: ok += 1
    else: ko += 1; print("ÉCHEC :", nom)

def gauss(q, d): return sum(int(mobius(e)) * q ** (d // e) for e in divisors(d)) // d
def puissances(q, n): return {pow(a, n, q) for a in range(1, q)}

# ---------------------------------------------------------------- le crible de F_q[T] : identités exactes
for qs, rows in D["crible"].items():
    q = int(qs)
    for r in rows:
        n = r["n"]
        check(f"π_{q}({n}) = Gauss", r["pi"] == gauss(q, n))
        if n >= 2:
            check(f"sans facteur carré q={q} n={n}", r["sansCarre"] == q ** n - q ** (n - 1))
            check(f"Σ μ = 0, q={q} n={n}", r["sommeMu"] == 0)
        check(f"h = T et h = T + 1 (T ↦ T + 1), q={q} n={n}", r["paires"]["T"] == r["paires"]["T+1"])
        # T ↦ aT envoie le décalage c sur a^(−n) c, et f ↦ f + c envoie c sur −c : comptes égaux si 2 ∈ ±(F_q^*)^n
        if 2 % q in {(s * e) % q for s in puissances(q, n) for e in (1, q - 1)}:
            check(f"h = 1 et h = 2 (changement de variable), q={q} n={n}", r["paires"]["1"] == r["paires"]["2"])
        if r["pellet"]:
            okp, zero, ech = r["pellet"]
            check(f"Pellet q={q} n={n}", ech == 0 and okp == r["sansCarre"] and zero == q ** n - r["sansCarre"])

# ---------------------------------------------------------------- recomptes exhaustifs par sympy pour les petits cas
def mu(f, q):
    if not gf_sqf_p(f, q, ZZ): return 0
    return (-1) ** len(gf_factor_sqf(f, q, ZZ)[1])
def plus(f, h, q):              # f + h, coefficients du plus haut degré au plus bas ; h donné du plus bas au plus haut
    g = f[:]
    for i, c in enumerate(h): g[-1 - i] = (g[-1 - i] + c) % q
    return g
HS = {"1": [1], "T": [0, 1], "T2+T": [0, 1, 1], "T2": [0, 0, 1]}
for q, nmax in ((3, 10), (5, 6), (7, 5), (11, 4), (13, 3)):
    rows = {r["n"]: r for r in D["crible"][str(q)]}
    for n in range(3, nmax + 1):
        cnt = {h: 0 for h in HS}; ch = 0
        for low in itertools.product(range(q), repeat=n):
            f = [1] + list(low)
            irr_f = gf_irreducible_p(f, q, ZZ)
            if irr_f:
                for h, hd in HS.items():
                    if gf_irreducible_p(plus(f, hd, q), q, ZZ): cnt[h] += 1
            ch += mu(f, q) * mu(plus(f, [1], q), q)
        for h in HS:
            check(f"paires h={h} q={q} n={n} (sympy)", cnt[h] == rows[n]["paires"][h])
        check(f"Chowla q={q} n={n} (sympy)", ch == rows[n]["chowla1"])

# ---------------------------------------------------------------- Pellet sur des tirages de grand degré (sympy, indépendant du C)
T = symbols('T')
random.seed(5)
for q, n, k in ((3, 15, 120), (5, 11, 120), (13, 7, 120)):
    for _ in range(k):
        f = [1] + [random.randrange(q) for _ in range(n)]
        m = mu(f, q)
        dsc = int(discriminant(Poly(f, T, modulus=q))) % q
        chi = 0 if dsc == 0 else (1 if pow(dsc, (q - 1) // 2, q) == 1 else -1)
        check(f"Pellet tirage q={q} n={n}", m == (-1) ** n * chi)

# ---------------------------------------------------------------- le terme constant (q = 13)
tc = D["terme_constant"]
check("μ(f + c) = (−1)^5 χ(disc) pour les 13 valeurs de c", all(l["mu"] == l["pellet"] for l in tc["lignes"]))
check("D_f(c) de degré n − 1 = 4", tc["degre_Dc"] == 4)
check("racines de D_f = c où f + c a un facteur carré", sorted(l["c"] for l in tc["lignes"] if l["mu"] == 0) == tc["racines_Dc"])

# ---------------------------------------------------------------- séries singulières, Mertens de Rosen, seuils
for qs, h in D["series"].items():
    q = int(qs)
    s = sum(gauss(q, d) * math.log1p(-1 / (q ** d - 1) ** 2) for d in range(1, 80))
    check(f"S_{q}(1) par une seconde somme", abs(math.exp(s) - h["1"]) < 1e-12)
    check(f"S_{q}(T) = S_{q}(1)(q − 1)/(q − 2)", abs(h["T"] - h["1"] * (q - 1) / (q - 2)) < 1e-12)
    check(f"S_{q}(T² + T) = S_{q}(1)((q − 1)/(q − 2))²", abs(h["T2+T"] - h["1"] * ((q - 1) / (q - 2)) ** 2) < 1e-12)
for qs, P in D["poids"].items():
    irr = P["irreductibles"]
    check(f"Mertens de Rosen, q={qs} : n L_n e^γ → e^(−1/(2n))", abs(irr[59][2] - math.exp(-1 / 120)) < 1e-4)
    # q ≥ 3 : le poids monte vers e^(−γ) ; q = 2 : il descend (log_q(q/(q − 1)) dépasse 1/2)
    mono = all(a[1] < b[1] for a, b in zip(irr[9:], irr[10:])) if int(qs) >= 3 else all(a[1] > b[1] for a, b in zip(irr[9:], irr[10:]))
    check(f"poids des irréductibles q={qs} : convergence monotone vers e^(−γ)", mono and abs(irr[-1][1] / D["mesure_irreductibles"] - 1) < 0.01)
for ps, (k, qk) in D["seuil_SS"].items():
    p = int(ps)
    check(f"seuil de Sawin et Shusterman, p={p}", qk == p ** k and qk > 685090 * p * p and p ** (k - 1) <= 685090 * p * p)
check("e^(−γ)", abs(D["mesure_irreductibles"] - float(mp.e ** -mp.euler)) < 1e-15)

# ---------------------------------------------------------------- entiers : fonction de Mertens (OEIS A084237)
A084237 = {10: -1, 100: 1, 1000: 2, 10 ** 4: -23, 10 ** 5: -48, 10 ** 6: 212, 10 ** 7: 1037, 10 ** 8: 1928, 10 ** 9: -222, 10 ** 10: -33722}
for z in D["entiers"]:
    check(f"M({z['x']}) (A084237)", A084237[z["x"]] == z["M"])
# Chowla à deux points sur les entiers jusqu'à 10^5 par un calcul direct
N = 10 ** 5 + 2
mu_z = [1] * (N + 1); mu_z[0] = 0
for p in range(2, N + 1):
    if all(p % d for d in range(2, int(p ** 0.5) + 1)):
        for m in range(p, N + 1, p): mu_z[m] = -mu_z[m]
        for m in range(p * p, N + 1, p * p): mu_z[m] = 0
C5 = sum(mu_z[n] * mu_z[n + 1] for n in range(1, 10 ** 5 + 1))
check("C(10^5) direct", C5 == [z for z in D["entiers"] if z["x"] == 10 ** 5][0]["C"])

print(f"{ok} contrôles réussis, {ko} échecs")

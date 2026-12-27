# -*- coding: utf-8 -*-
"""Les cribles MS, encart VII : contrôle indépendant des nombres de l'encart.
Usage : python3 controle.py   (après calcul.py ; une demi-minute)"""
import math, json, os, random
import numpy as np
import mpmath as mp
from sympy import primerange, isprime, factorint

ICI = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(ICI, 'resultats', 'calcul.json')))
ok = ko = 0
def check(nom, cond):
    global ok, ko
    if cond: ok += 1
    else: ko += 1; print("ÉCHEC :", nom)

# ---------------------------------------------------------------- paires : crible numpy indépendant (impairs) jusqu'à 10^9
X1 = int(D["paires"]["X1"])
M = (X1 + 1100) // 2 + 1                       # bit i <-> 2i + 1
s = np.ones(M, dtype=bool); s[0] = False
for p in range(3, int((X1 + 1100) ** 0.5) + 1, 2):
    if s[p // 2]: s[p * p // 2::p] = False
idx = np.nonzero(s[:X1 // 2 + 1])[0]           # premiers impairs <= X1
check("π(10^9) par le crible numpy", len(idx) + 1 == D["paires"]["pi1"])
tab = {t[0]: t for t in D["paires"]["table"]}
for h in (2, 4, 6, 8, 30, 210, 420, 512, 996, 1000):
    c = int(s[idx + h // 2].sum())
    check(f"paires h={h} jusqu'à 10^9 (crible numpy)", c == tab[h][2])
random.seed(7)
for h in random.sample(range(10, 1000, 2), 30):
    check(f"paires h={h} jusqu'à 10^9 (tirage)", int(s[idx + h // 2].sum()) == tab[h][2])
# produits directs sur les premiers jusqu'à 10^8 : constantes polynomiales et des k-uplets
P = 2 * idx[idx < 5 * 10 ** 7].astype(np.int64) + 1          # premiers impairs <= 10^8
P = P[P > 1]
lp = np.log(P.astype(float))
def prod_log(nu, start_mask=None):
    v = np.log1p(-nu / P) - np.log1p(-1.0 / P)
    return v
chi4 = np.where(P % 4 == 1, 1.0, -1.0)
leg = np.zeros(163); 
for a in range(1, 163): leg[a] = 1.0 if pow(a, 81, 163) == 1 else -1.0
chi163 = leg[P % 163]
nu_n2 = 1 + chi4                                                # n^2 + 1, p impair
nu_e41 = np.where(P == 163, 1.0, 1 + chi163)                    # n^2 + n + 41, p impair
S_n2 = math.exp(np.sum(np.log1p(-nu_n2 / P) - np.log1p(-1.0 / P)))            # facteur de 2 : 1
S_e41 = 2 * math.exp(np.sum(np.log1p(-nu_e41 / P) - np.log1p(-1.0 / P)))      # facteur de 2 : 2
_S = {"n2+1": S_n2, "euler41": S_e41}
Q = P[P >= 5]
S_tri = 4.5 * math.exp(np.sum(np.log1p(-3.0 / Q) - 3 * np.log1p(-1.0 / Q)))
S_qua = 13.5 * math.exp(np.sum(np.log1p(-4.0 / Q) - 4 * np.log1p(-1.0 / Q)))
_S.update({"triplets": S_tri, "quadruplets": S_qua})
# contenus aux derniers gardiens sous 10^8 (premiers et jumeaux), par sommes de logarithmes
th = math.log(2) + float(np.sum(lp))
Lp = math.log(0.5) + float(np.sum(np.log1p(-1.0 / P)))
Lj = math.log(0.5) + float(np.sum(np.log1p(-2.0 / P)))
_L8 = {"premiers": math.exp(Lp) * math.log(th), "jumeaux": math.exp(Lj) * math.log(th) ** 2}
del s, idx, P, Q, lp
# valeurs publiées : jumeaux sous 10^9 et 10^10 (OEIS A007508) ; π(10^9), π(10^10) (OEIS A006880)
check("jumeaux 10^9 et 10^10 (A007508)", tab[2][2] == 3424506 and tab[2][4] == 27412679)
check("π(10^9), π(10^10) (A006880)", (D["paires"]["pi1"], D["paires"]["piX"]) == (50847534, 455052511))
check("somme des colonnes du crible 30", sum(D["colonnes30"]["cols"].values()) + 1 == D["paires"]["piX"])
cols = {int(k): v for k, v in D["colonnes30"]["cols"].items()}
check("rayon 6k − 1", sum(cols[a] for a in (5, 11, 17, 23, 29)) == D["colonnes30"]["rayon_moins"])
check("rayon 6k + 1", sum(cols[a] for a in (1, 7, 13, 19)) == D["colonnes30"]["rayon_plus"])
li = float(mp.li(1e10) - mp.li(2))
check("Li(10^10)", abs(D["colonnes30"]["li"] - li) / li < 1e-9)
check("huit colonnes à ± 0,01 % de Li/8", all(abs(cols[a] / (li / 8) - 1) < 1e-4 for a in (1, 7, 11, 13, 17, 19, 23, 29)))

# ---------------------------------------------------------------- prévisions : intégrales par une autre subdivision
mp.mp.dps = 25
mp.li  # (déjà utilisé plus haut)
X = D["paires"]["X"]
for h in (2, 30, 1000):
    I = mp.quad(lambda t: 1 / (mp.log(t) * mp.log(t + h)), mp.linspace(2, 1000, 5) + [1e4, 1e6, 1e8, X])
    S2 = 2 * mp.mpf('0.66016181584686957392781211')
    x, sh = h, S2
    for p in factorint(h):
        if p > 2: sh *= mp.mpf(p - 1) / (p - 2)
    check(f"prévision h={h}", abs(float(sh * I) / tab[h][5] - 1) < 1e-8)

C2x = mp.mpf('0.66016181584686957392781211')
for h, t in tab.items():
    sh = 2 * C2x
    for p in factorint(h):
        if p > 2: sh *= mp.mpf(p - 1) / (p - 2)
    check(f"série singulière S({h})", abs(float(sh) - t[1]) < 1e-12)
random.seed(11)
for h in random.sample(sorted(tab), 40):
    I = mp.quad(lambda u: 1 / (mp.log(u) * mp.log(u + h)), [2, 10, 100, 1e3, 1e5, 1e7, 1e9, X])
    sh = mp.mpf(tab[h][1])
    check(f"prévision h={h} (autre découpage)", abs(float(sh * I) / tab[h][5] - 1) < 1e-8)
    check(f"rapport h={h}", abs(tab[h][4] / tab[h][5] - 1) < 3e-4)

# ---------------------------------------------------------------- constantes : valeurs connues et calcul mpmath direct
C = D["constantes"]
check("2C2", abs(C["jumeaux"] - 1.3203236316937391) < 2e-9)
check("constante des triplets", abs(C["triplets"] - 2.8582485957192) < 1e-8)
check("constante des quadruplets", abs(C["quadruplets"] - 4.1511808632) < 3e-8)
check("constante de n² + 1 (Shanks)", abs(C["n2+1"] - 1.3728134628) < 1e-9)
check("sexy = 2 × jumeaux", abs(C["sexy"] - 2 * C["jumeaux"]) < 1e-12)
check("cousins = Sophie Germain = jumeaux", abs(C["cousins"] - C["jumeaux"]) < 1e-12 and abs(C["sophie"] - C["jumeaux"]) < 1e-12)
for k, v in _S.items():
    check(f"constante {k} : produit direct jusqu'à 10^8", abs(v / C[k] - 1) < 2e-4)
for k, v in _L8.items():
    check(f"contenu {k} au gardien 99 999 989", abs(v - dict(D["contenus"][k]["paliers"])[99999989]) < 1e-9)
check("Euler 41 : rapport 4,836 de l'encart IV", abs(C["euler41"] / C["n2+1"] - 4.836) < 1e-3)
g = float(mp.euler)
for k, m in (("premiers", 1), ("jumeaux", 2), ("triplets", 3), ("quadruplets", 4), ("n2+1", 1), ("euler41", 1)):
    check(f"mesure {k}", abs(D["mesures"][k] - math.exp(-m * g) * C[k]) < 1e-12)

# ---------------------------------------------------------------- contenus de jauge : produit direct en précision mpmath
mp.mp.dps = 30
P6 = list(primerange(2, 10 ** 6))
def leg163(p): return 1 if pow(p % 163, 81, 163) == 1 else -1
FAM = (("premiers", 1, lambda p: 1), ("jumeaux", 2, lambda p: 1 if p == 2 else 2),
       ("triplets", 3, lambda p: {2: 1, 3: 2}.get(p, 3)), ("quadruplets", 4, lambda p: {2: 1, 3: 2}.get(p, 4)),
       ("n2+1", 1, lambda p: 1 if p == 2 else 1 + (1 if p % 4 == 1 else -1)),
       ("euler41", 1, lambda p: 0 if p == 2 else (1 if p == 163 else 1 + leg163(p))))
for fam, m, nu in FAM:
    L, th = mp.mpf(1), mp.mpf(0)
    for p in P6:
        L *= 1 - mp.mpf(nu(p)) / p; th += mp.log(p)
    lam = float(L * mp.log(th) ** m)
    ref = dict(D["contenus"][fam]["paliers"])[999983]
    check(f"contenu {fam} au gardien 999 983", abs(lam - ref) < 1e-9)
# escalier : les premières marches à la main
check("premier contenu (gardien 3)", abs(D["contenus"]["premiers"]["escalier"][0][1] - (1 / 3) * math.log(math.log(6))) < 1e-12)
check("jumeaux (gardien 3)", abs(D["contenus"]["jumeaux"]["escalier"][0][1] - (1 / 6) * math.log(math.log(6)) ** 2) < 1e-12)
# la minoration converge vers 1/mesure
for fam in ("premiers", "jumeaux"):
    ck = D["contenus"][fam]["minoration"]
    check(f"minoration {fam}", abs(ck[-1][1] * D["mesures"][fam] - 1) < 2e-4 and all(a[1] >= b[1] for a, b in zip(ck, ck[1:])))

# ---------------------------------------------------------------- l'inégalité de comptage sur la droite, en force brute
# niveau K = 7 (N = 510 510) : pour des intervalles U réunions de cases, mu(U) <= (|U| N_{k+2} + 2)/D_{k+2}
gard = [2, 3, 5, 7, 11, 13, 17]
for nom, viv in (("premiers", lambda a, p: a != 0), ("jumeaux", lambda a, p: a != 0 and a != (p - 2) % p)):
    NK = math.prod(gard)
    pos = [0]
    for p in gard:
        pos = [x * p + a for x in pos for a in range(p) if viv(a, p)]
    DK = len(pos)
    alive = np.zeros(NK, dtype=np.int64); alive[pos] = 1
    cum = np.concatenate([[0], np.cumsum(alive)])
    Dk = [1]; Nk = [1]
    for p in gard:
        Dk.append(Dk[-1] * sum(1 for a in range(p) if viv(a, p))); Nk.append(Nk[-1] * p)
    random.seed(1)
    bon = True
    for _ in range(20000):
        k = random.randint(1, 4)                    # 1/N_{k+1} <= |U| < 1/N_k, niveau k + 2 <= 6
        lo_len = NK // Nk[k + 1]; hi_len = NK // Nk[k] - 1
        t = random.randint(lo_len, hi_len)
        j = random.randint(0, NK - t)
        mu = (cum[j + t] - cum[j]) / DK
        borne = (t / NK * Nk[k + 2] + 2) / Dk[k + 2]
        if mu > borne + 1e-15: bon = False; break
    check(f"inégalité de comptage, {nom}", bon)

# ---------------------------------------------------------------- moyenne de Gallagher : recalcul sympy pour H <= 10^4
C2 = 0.66016181584686957392781211
tot = 0.0
for h in range(2, 10 ** 4 + 1, 2):
    sh = 2 * C2
    for p in factorint(h):
        if p > 2: sh *= (p - 1) / (p - 2)
    tot += sh
gal = {Hh: a for Hh, a, _ in D["gallagher"]}
w = 0.0
for h in range(2, 10 ** 4 + 1, 2):
    sh = 2 * C2
    for p in factorint(h):
        if p > 2: sh *= (p - 1) / (p - 2)
    w += (10 ** 4 - h) * sh
msd = dict(D["montgomery_soundararajan"]["valeurs"])
check("somme pondérée 10^4", abs((w - 0.5e8 + 0.5e4 * math.log(1e4)) / 1e4 - msd[10 ** 4]) < 1e-9)
check("constante A de Montgomery et Soundararajan", abs(D["montgomery_soundararajan"]["A"] - (1 - float(mp.euler) - math.log(2 * math.pi)) / 2) < 1e-15)
check("somme pondérée 10^6 → A", abs(msd[10 ** 6] - D["montgomery_soundararajan"]["A"]) < 5e-5)
check("Gallagher 10^4", abs(tot / 10 ** 4 - gal[10 ** 4]) < 1e-12)
check("Gallagher croît vers 1", all(a < b for a, b in zip(list(gal.values()), list(gal.values())[1:])) and abs(gal[10 ** 6] - 1) < 1e-5)

# ---------------------------------------------------------------- rapports des paires
r = D["paires"]["resume_X"]
check("rapports à 10^10 dans [0,9997 ; 1,0003]", r["min"] > 0.9997 and r["max"] < 1.0003 and r["hors_0_05pc"] == 0)
print(f"{ok} contrôles réussis, {ko} échecs")

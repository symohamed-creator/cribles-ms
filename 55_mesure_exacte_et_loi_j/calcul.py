# -*- coding: utf-8 -*-
"""Les cribles MS, encart VII : la mesure exacte d'une poussière (jauge de Hausdorff) et la loi J en moyenne.
Usage : python3 calcul.py resultats/paires_1e10.txt > resultats/calcul.txt   (écrit aussi resultats/calcul.json)
Demande numpy, sympy, mpmath ; une quinzaine de secondes."""
import math, json, sys, os, time
import numpy as np
import mpmath as mp

ICI = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(ICI, 'resultats'), exist_ok=True)
t0 = time.time()
GAMMA = float(mp.euler)
OUT = {}

def crible(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False; s[4::2] = False
    for p in range(3, int(n ** 0.5) + 1, 2):
        if s[p]: s[p * p::2 * p] = False
    return s

PMAX = 10 ** 8
S = crible(PMAX)
P = np.nonzero(S)[0].astype(np.int64)
print(f"# {len(P)} premiers jusqu'à 10^8 ({time.time() - t0:.1f} s)", file=sys.stderr)

# ---------------------------------------------------------------------- nombres de restes fermés nu(p)
def legendre_vec(a, p):
    # (a/p) pour p premier impair ne divisant pas a, par le critère d'Euler (vectorisé par paquets)
    out = np.empty(len(p), dtype=np.int64)
    for i in range(0, len(p), 200000):
        q = p[i:i + 200000]
        out[i:i + 200000] = [1 if pow(int(a) % int(x), (int(x) - 1) // 2, int(x)) == 1 else -1 for x in q]
    return out

def nu_formes(decalages):
    # formes n + h : nu(p) = nombre de restes distincts -h mod p
    nu = np.empty(len(P), dtype=np.int64)
    small = P < 200
    for i in np.nonzero(small)[0]:
        p = int(P[i]); nu[i] = len({(-h) % p for h in decalages})
    nu[~small] = len(decalages)
    return nu

FAM = {}
FAM["premiers"] = dict(m=1, nu=np.ones(len(P), dtype=np.int64), nom="premiers n")
FAM["jumeaux"] = dict(m=2, nu=nu_formes([0, 2]), nom="jumeaux (n, n + 2)")
FAM["cousins"] = dict(m=2, nu=nu_formes([0, 4]), nom="cousins (n, n + 4)")
FAM["sexy"] = dict(m=2, nu=nu_formes([0, 6]), nom="sexy (n, n + 6)")
sg = np.full(len(P), 2, dtype=np.int64); sg[0] = 1                      # n(2n + 1) : une seule racine modulo 2
FAM["sophie"] = dict(m=2, nu=sg, nom="Sophie Germain (n, 2n + 1)")
FAM["triplets"] = dict(m=3, nu=nu_formes([0, 2, 6]), nom="triplets (n, n + 2, n + 6)")
FAM["quadruplets"] = dict(m=4, nu=nu_formes([0, 2, 6, 8]), nom="quadruplets (n, n + 2, n + 6, n + 8)")
chi4 = np.where(P % 4 == 1, 1, -1); n2 = 1 + chi4; n2[0] = 1            # n² + 1 : nu(2) = 1
FAM["n2+1"] = dict(m=1, nu=n2, nom="n² + 1")
odd = P > 2
leg163 = np.zeros(len(P), dtype=np.int64)
qr163 = set((x * x) % 163 for x in range(1, 163))
leg163[odd] = [1 if (int(p) % 163) in qr163 else (0 if p == 163 else -1) for p in P[odd]]   # (−163/p) = (p/163)
n41 = 1 + leg163; n41[0] = 0                                             # n² + n + 41 : jamais pair
n41[P == 163] = 1
FAM["euler41"] = dict(m=1, nu=n41, nom="n² + n + 41")
print(f"# restes fermés ({time.time() - t0:.1f} s)", file=sys.stderr)

# ---------------------------------------------------------------------- constantes S_F (limites)
lp = np.log(P.astype(np.float64))
def serie_singuliere(nu, m):
    t = np.log1p(-nu / P) - m * np.log1p(-1.0 / P)
    return float(np.exp(t.sum()))
CONST = {}
for k, F in FAM.items():
    CONST[k] = serie_singuliere(F["nu"], F["m"])
# polynômes : produit conditionnellement convergent, recalculé par L(1, chi) pour la précision
def produit_absolu(chi_vals, mask):
    # prod sur p de (1 − chi/(p−1)) / (1 − chi/p), absolument convergent
    c = chi_vals[mask].astype(np.float64); p = P[mask].astype(np.float64)
    return float(np.exp((np.log1p(-c / (p - 1)) - np.log1p(-c / p)).sum()))
L4 = math.pi / 4
CONST["n2+1"] = (1 / L4) * produit_absolu(chi4, odd)                       # facteur 1 en 2
L163 = math.pi / math.sqrt(163)                                            # nombre de classes 1
m41 = odd & (P != 163)
CONST["euler41"] = 2 * (1 / L163) / (1 - (-1) / 2) * produit_absolu(leg163, m41)   # facteur 2 en 2, 1 en 163
OUT["constantes"] = CONST
MES = {k: math.exp(-FAM[k]["m"] * GAMMA) * CONST[k] for k in FAM}
OUT["mesures"] = MES

# ---------------------------------------------------------------------- contenus de jauge Lambda_k = L_k (ln ln N_k)^m
theta = np.cumsum(lp)
lnln = np.log(theta)
paliers = [10 ** j for j in range(2, 9)]
idx_pal = [int(np.searchsorted(P, X, side='right')) - 1 for X in paliers]
CONT = {}
for k, F in FAM.items():
    logL = np.cumsum(np.log1p(-F["nu"] / P))
    with np.errstate(invalid='ignore', divide='ignore'):
        lam = np.exp(logL) * lnln ** F["m"]
    CONT[k] = dict(paliers=[(int(P[i]), float(lam[i])) for i in idx_pal],
                   escalier=[(int(P[i]), float(lam[i])) for i in range(1, 25)])
    # constante de la minoration : c_k = (1 + 2/p_{k+2}) / (L_{k+2} (ln ln N_k)^m), comparée à 1/mesure
    ck = [(int(P[i]), float((1 + 2 / P[i + 2]) / (math.exp(logL[i + 2]) * lnln[i] ** F["m"])))
          for i in idx_pal[:-1]]
    CONT[k]["minoration"] = ck
OUT["contenus"] = CONT
print(f"# contenus de jauge ({time.time() - t0:.1f} s)", file=sys.stderr)

# ---------------------------------------------------------------------- paires (p, p + h)
C2 = float(mp.mpf('0.6601618158468695739278121100145'))
def S_h(h):
    if h % 2: return 0.0
    s, x, p = 2 * C2, h, 3
    while x % 2 == 0: x //= 2
    while p * p <= x:
        if x % p == 0:
            s *= (p - 1) / (p - 2)
            while x % p == 0: x //= p
        p += 2
    if x > 1: s *= (x - 1) / (x - 2)
    return s
fichier = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ICI, 'resultats', 'paires_1e10.txt')
lig = open(fichier).read().split("\n")
X1, X = None, None
paires = {}
for l in lig:
    if l.startswith("# paires"):
        X1 = float(l.split("X1 = ")[1].split()[0].rstrip(",")); X = float(l.split(" X = ")[1].split()[0].rstrip(","))
    if l.startswith("h "):
        _, h, c1, c = l.split(); paires[int(h)] = (int(c1), int(c))
    if l.startswith("pi "):
        pi1, piX = map(int, l.split()[1:])
    if l.startswith("colonnes"):
        cols = {int(a): int(b) for a, b in (t.split(":") for t in l.split()[1:])}
mp.mp.dps = 15
def I(Xm, h):
    return float(mp.quad(lambda t: 1 / (mp.log(t) * mp.log(t + h)), [2, 10, 1e3, 1e5, 1e7, Xm]))
I1_0, IX_0 = I(X1, 0), I(X, 0)
rat1, ratX, rows = {}, {}, []
for h, (c1, c) in sorted(paires.items()):
    s = S_h(h)
    rows.append((h, s, c1, c))
# intégrales exactes ln t · ln(t + h) pour chaque h (une seconde chacune au plus)
PRED = {}
for h, s, c1, c in rows:
    PRED[h] = (s * I(X1, h), s * I(X, h))
for h, s, c1, c in rows:
    rat1[h] = c1 / PRED[h][0]; ratX[h] = c / PRED[h][1]
r = np.array([ratX[h] for h in sorted(ratX)])
r1 = np.array([rat1[h] for h in sorted(rat1)])
OUT["paires"] = dict(X1=X1, X=X, pi1=pi1, piX=piX,
                     table=[(h, S_h(h), paires[h][0], PRED[h][0], paires[h][1], PRED[h][1]) for h in sorted(paires)],
                     resume_X=dict(moyenne=float(r.mean()), ecart=float(r.std()), min=float(r.min()), max=float(r.max()),
                                   hors_0_1pc=int((abs(r - 1) > 0.001).sum()), hors_0_05pc=int((abs(r - 1) > 0.0005).sum())),
                     resume_X1=dict(moyenne=float(r1.mean()), ecart=float(r1.std()), min=float(r1.min()), max=float(r1.max()),
                                    hors_0_1pc=int((abs(r1 - 1) > 0.001).sum()), hors_0_5pc=int((abs(r1 - 1) > 0.005).sum())),
                     somme_X=dict(comptes=int(sum(paires[h][1] for h in paires)), prevus=float(sum(PRED[h][1] for h in paires))))
# une forme : les colonnes du MS-30 et les deux rayons
liX = float(mp.li(X) - mp.li(2))
OUT["colonnes30"] = dict(cols=cols, li=liX, rayon_moins=sum(cols[a] for a in (11, 17, 23, 29)) + 1,
                         rayon_plus=sum(cols[a] for a in (1, 7, 13, 19)))
print(f"# paires ({time.time() - t0:.1f} s)", file=sys.stderr)

# ---------------------------------------------------------------------- moyenne de Gallagher : (1/H) somme_{h <= H} S(h) -> 1
HMAX = 10 ** 6
spf = np.zeros(HMAX + 1, dtype=np.int64)
for p in range(2, HMAX + 1):
    if spf[p] == 0:
        spf[p::p] = np.where(spf[p::p] == 0, p, spf[p::p])
Sh = np.zeros(HMAX + 1)
for h in range(2, HMAX + 1, 2):
    x, s = h, 2 * C2
    while x > 1:
        p = int(spf[x])
        if p > 2: s *= (p - 1) / (p - 2)
        while x % p == 0: x //= p
    Sh[h] = s
cum = np.cumsum(Sh)
OUT["gallagher"] = [(Hh, float(cum[Hh] / Hh), float(Hh - cum[Hh])) for Hh in (10, 100, 1000, 10 ** 4, 10 ** 5, 10 ** 6)]
print(f"# Gallagher ({time.time() - t0:.1f} s)", file=sys.stderr)
# somme pondérée de Montgomery et Soundararajan : Σ_{h ≤ H} (H − h) S(h) = H²/2 − (H ln H)/2 + A H + O(H^(1/2+ε))
A_MS = (1 - GAMMA - math.log(2 * math.pi)) / 2
idx = np.arange(HMAX + 1, dtype=float)
OUT["montgomery_soundararajan"] = dict(A=A_MS, valeurs=[
    (Hh, float((np.sum((Hh - idx[:Hh + 1]) * Sh[:Hh + 1]) - 0.5 * Hh * Hh + 0.5 * Hh * math.log(Hh)) / Hh))
    for Hh in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6)])

json.dump(OUT, open(os.path.join(ICI, 'resultats', 'calcul.json'), 'w'), ensure_ascii=False, indent=1)

# ---------------------------------------------------------------------- résumé
print("# Encart VII : mesure exacte des poussières et loi J en moyenne")
print(f"\n## Mesures exactes H^(h_m)(K_F) = e^(−mγ) S_F et contenus de jauge (γ = {GAMMA:.10f})")
print(f"{'famille':<38} m   S_F            mesure        " + " ".join(f"p<=10^{j}" for j in range(2, 9)))
for k, F in FAM.items():
    print(f"{F['nom']:<38} {F['m']}   {CONST[k]:.10f}   {MES[k]:.8f}   " + " ".join(f"{v:.5f}" for _, v in CONT[k]["paliers"]))
print("\nminoration : c_k = (1 + 2/p_(k+2)) / (L_(k+2) (ln ln N_k)^m), à comparer à 1/mesure")
for k in ("premiers", "jumeaux"):
    print(f"  {k} : 1/mesure = {1 / MES[k]:.6f} ; c_k = " + ", ".join(f"{v:.6f} (p_k = {p})" for p, v in CONT[k]["minoration"]))
print("\nescalier des contenus (premiers, jumeaux) aux premiers gardiens :")
for (p, a), (_, b) in zip(CONT["premiers"]["escalier"], CONT["jumeaux"]["escalier"]):
    print(f"  p_k = {p:>3} : {a:.5f}  {b:.5f}")
pr = OUT["paires"]
print(f"\n## Paires (p, p + h), h pair ≤ 1000 : π(10^{round(math.log10(X1))}) = {pi1}, π(10^{round(math.log10(X))}) = {piX}")
for h, s, c1, p1, c, pX in pr["table"][:15] + [t for t in pr["table"] if t[0] in (30, 210, 420, 630, 840, 1000)]:
    print(f"  h = {h:>4}  S(h) = {s:.6f}  p ≤ X1 : {c1:>10} / {p1:12.1f} = {c1 / p1:.5f}   p ≤ X : {c:>11} / {pX:14.1f} = {c / pX:.5f}")
print("  rapports à X  :", pr["resume_X"])
print("  rapports à X1 :", pr["resume_X1"])
print("  somme sur h à X :", pr["somme_X"], pr["somme_X"]["comptes"] / pr["somme_X"]["prevus"])
co = OUT["colonnes30"]
print(f"\n## Une forme : premiers ≤ 10^10 par colonne du MS-30 (Li(X)/8 = {liX / 8:.1f})")
print("  ", {a: (n, round(n / (liX / 8), 6)) for a, n in co["cols"].items() if a not in (3, 5)})
print("\n## Moyenne de Gallagher (1/H) Σ_{h ≤ H} S(h), et H − Σ S(h)")
for Hh, a, d in OUT["gallagher"]:
    print(f"  H = {Hh:>8} : {a:.6f}   H − Σ = {d:.4f}   (½ ln H = {0.5 * math.log(Hh):.4f})")
ms = OUT["montgomery_soundararajan"]
print(f"\n## Somme pondérée (Montgomery et Soundararajan) : (Σ (H − h) S(h) − H²/2 + H ln H / 2) / H → A = {ms['A']:.6f}")
for Hh, v in ms["valeurs"]:
    print(f"  H = {Hh:>8} : {v:.6f}")
print(f"\n# total {time.time() - t0:.1f} s", file=sys.stderr)

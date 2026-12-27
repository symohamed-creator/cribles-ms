# -*- coding: utf-8 -*-
"""Les cribles MS, encart VIII : la poussière de F_q[T], sa mesure exacte, la loi J paire par paire, la parité lue par le corps
des constantes.
Usage : python3 calcul.py > resultats/calcul.txt   (lit resultats/fq_*.txt et resultats/mobius_1e10.txt ; écrit resultats/calcul.json)
Demande sympy et mpmath ; quelques secondes."""
import math, json, os, re, sys
import mpmath as mp
from sympy import factorint, divisors, mobius
from sympy.polys.galoistools import gf_factor_sqf, gf_sqf_p, gf_irreducible_p
from sympy.polys.domains import ZZ

ICI = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(ICI, 'resultats')
mp.mp.dps = 30
G = mp.euler
OUT = {}
QS = (3, 5, 7, 11, 13)

def pi_q(q, d):                      # formule de Gauss : nombre d'unitaires irréductibles de degré d sur F_q
    return sum(int(mobius(e)) * q ** (d // e) for e in divisors(d)) // d

# ---------------------------------------------------------------------- séries singulières de F_q[T]
def S1(q, D=400):
    """S_q(1) = prod_P (1 - 1/(|P| - 1)^2), produit sur les irréductibles rangés par degré."""
    s = mp.mpf(0)
    for d in range(1, D + 1):
        t = pi_q(q, d) * mp.log1p(-1 / (mp.mpf(q) ** d - 1) ** 2)
        s += t
        if abs(t) < mp.mpf(10) ** -28: break
    return mp.e ** s
def mult(q, nb_deg1):                # facteur (|P| − 1)/(|P| − 2) par irréductible P de degré 1 divisant h
    return (mp.mpf(q - 1) / (q - 2)) ** nb_deg1
SH = {"1": 0, "T": 1, "T+1": 1, "T2": 1, "T2+T": 2}
CONST = {q: {h: S1(q) * mult(q, k) for h, k in SH.items()} for q in QS}
OUT["series"] = {str(q): {h: float(v) for h, v in CONST[q].items()} for q in QS}
OUT["S1_grand_q"] = [(q, float(S1(q))) for q in (3, 5, 7, 11, 13, 101, 1009, 10007, 100003)]

# ---------------------------------------------------------------------- Mertens de Rosen et poids de jauge (en base q)
def poids(q, nmax, nu):
    """Poids de jauge en fin de bloc de degré n : L_n · (log_q D_n)^m, avec L_n = prod (1 - nu/|P|) et |N_n| = q^D_n."""
    m = nu
    logL = mp.mpf(0); Dn = 0; out = []
    for n in range(1, nmax + 1):
        pn = pi_q(q, n)
        logL += pn * mp.log1p(-mp.mpf(nu) / mp.mpf(q) ** n)          # log1p : 1 − ν/q^n ne s'arrondit pas à 1
        Dn += n * pn
        L = mp.e ** logL
        out.append((n, float(L * (mp.log(Dn) / mp.log(q)) ** m), float(n * L * mp.e ** G) if nu == 1 else None))
    return out
MES1 = float(mp.e ** -G); MES2 = {q: float(mp.e ** (-2 * G) * CONST[q]["1"]) for q in QS}
OUT["mesure_irreductibles"] = MES1
OUT["mesure_jumeaux"] = {str(q): MES2[q] for q in QS}
OUT["poids"] = {str(q): {"irreductibles": poids(q, 60, 1), "jumeaux": poids(q, 60, 2) if q > 2 else None} for q in (2,) + QS}
# la constante du lemme de Rosen : −Σ ln(1 − 1/|P|) − ln M − γ ≈ 1/(2M)
OUT["rosen_terme"] = {str(q): [(M, float(-sum(pi_q(q, d) * mp.log1p(-mp.mpf(q) ** -d) for d in range(1, M + 1)) - mp.log(M) - G) * 2 * M)
                               for M in (10, 20, 40)] for q in (3, 5, 13)}

# ---------------------------------------------------------------------- comptes du crible de F_q[T]
def lire(q):
    rows = []
    for line in open(os.path.join(R, f'fq_{q}.txt')):
        t = line.split()
        if not t: continue
        d = {}
        d["n"] = int(t[t.index("n") + 1]); d["pi"] = int(t[t.index("pi") + 1])
        d["sansCarre"] = int(t[t.index("sansCarre") + 1]); d["sommeMu"] = int(t[t.index("sommeMu") + 1])
        d["chowla1"] = int(t[t.index("chowla1") + 1]); d["chowlaT"] = int(t[t.index("chowlaT") + 1])
        for h in ("1", "2", "T", "T+1", "T2+T", "T2"):
            i = t.index("h=" + h); d["h" + h] = int(t[i + 1])
        if "pellet" in t:
            i = t.index("pellet"); d["pellet"] = (int(t[i + 2]), int(t[i + 4]), int(t[i + 6]))
        d["temps"] = float(t[t.index("temps") + 1])
        rows.append(d)
    return rows
TAB = {}
for q in QS:
    rows = lire(q); out = []
    for d in rows:
        n = d["n"]
        pred = {h: float(CONST[q][h]) * q ** n / n ** 2 for h in ("1", "T", "T2+T", "T2")}
        out.append(dict(n=n, pi=d["pi"], gauss=pi_q(q, n), sansCarre=d["sansCarre"], sommeMu=d["sommeMu"],
                        chowla1=d["chowla1"], chowlaT=d["chowlaT"], chowla1_norm=d["chowla1"] / q ** n,
                        paires={h: d["h" + h] for h in ("1", "2", "T", "T+1", "T2+T", "T2")},
                        prevues={h: pred[h] for h in pred},
                        rapports={h: d["h" + h] / pred[h] if pred[h] else None for h in pred},
                        pellet=d.get("pellet"), temps=d["temps"]))
    TAB[q] = out
OUT["crible"] = {str(q): TAB[q] for q in QS}

# ---------------------------------------------------------------------- seuil de Sawin et Shusterman : q > 685 090 p²
OUT["seuil_SS"] = {}
for p in QS:
    k = 1
    while p ** k <= 685090 * p * p: k += 1
    OUT["seuil_SS"][str(p)] = (k, p ** k)

# ---------------------------------------------------------------------- entiers : Mertens et Chowla jusqu'à 10^10
Z = []
for line in open(os.path.join(R, 'mobius_1e10.txt')):
    t = line.split()
    if len(t) >= 6: Z.append((int(t[1]), int(t[3]), int(t[5])))
OUT["entiers"] = [dict(x=x, M=M, C=C, C_norm=C / x) for x, M, C in Z]

# ---------------------------------------------------------------------- la parité lue par le terme constant (q = 13, degré 5)
q0 = 13
f0 = [1, 0, 7, 10, 7, 1]         # T^5 + 7T^3 + 10T^2 + 7T + 1, coefficients du plus haut degré au plus bas
def disc(f, q):
    from sympy import Poly, symbols, discriminant
    T = symbols('T')
    P = Poly(f, T, modulus=q)
    return int(discriminant(P)) % q
def chi(x, q):
    x %= q
    return 0 if x == 0 else (1 if pow(x, (q - 1) // 2, q) == 1 else -1)
def mu_poly(f, q):
    if not gf_sqf_p(f, q, ZZ): return 0, None
    lc, fac = gf_factor_sqf(f, q, ZZ)
    return (-1) ** len(fac), sorted(len(g) - 1 for g in fac)
ligne = []
for c in range(q0):
    f = f0[:]; f[-1] = (f[-1] + c) % q0
    m, degs = mu_poly(f, q0)
    D = disc(f, q0)
    ligne.append(dict(c=c, mu=m, degres=degs, disc=D, chi=chi(D, q0), pellet=(-1) ** 5 * chi(D, q0)))
# le discriminant comme polynôme en c : racines = − valeurs critiques de f0
from sympy import Poly, symbols, discriminant, factor_list
Tt, cc = symbols('T c')
Dc = Poly(discriminant(Poly([1, 0, 7, 10, 7, 1 + cc], Tt).as_expr(), Tt), cc)
Dc_mod = Poly(Dc.as_expr(), cc, modulus=q0)
racines = sorted(c for c in range(q0) if Dc_mod.eval(c) % q0 == 0)
OUT["terme_constant"] = dict(q=q0, f="T^5 + 7T^3 + 10T^2 + 7T + 1", lignes=ligne, degre_Dc=Dc_mod.degree(), racines_Dc=racines,
                             Dc=str(Dc_mod.as_expr()), chowla_c=sum(ligne[c]["mu"] * ligne[(c + 1) % q0]["mu"] for c in range(q0 - 1)))

json.dump(OUT, open(os.path.join(R, 'calcul.json'), 'w'), ensure_ascii=False, indent=1, default=str)

# ---------------------------------------------------------------------- résumé
print("# Encart VIII : F_q[T]")
print(f"\n## Mesure exacte des poussières (jauge en base q) : irréductibles e^(−γ) = {MES1:.6f} pour tout q")
for q in (2,) + QS:
    pi1 = OUT["poids"][str(q)]["irreductibles"]
    print(f"  q = {q:>2} : poids aux degrés 5, 10, 20, 40, 60 :", ", ".join(f"{pi1[n - 1][1]:.5f}" for n in (5, 10, 20, 40, 60)),
          f"| n·L_n·e^γ au degré 60 : {pi1[59][2]:.6f}")
print("\n## Jumeaux (f, f + 1) : S_q(1), mesure e^(−2γ) S_q(1), poids aux degrés 10, 20, 40, 60")
for q in QS:
    pj = OUT["poids"][str(q)]["jumeaux"]
    print(f"  q = {q:>2} : S = {float(CONST[q]['1']):.8f}  mesure = {MES2[q]:.6f}  poids : " + ", ".join(f"{pj[n - 1][1]:.5f}" for n in (10, 20, 40, 60)))
print("  S_q(1) pour q grand :", ", ".join(f"q = {q} : {v:.6f}" for q, v in OUT["S1_grand_q"]))
print("  terme de Rosen 2M(−Σ ln(1 − 1/|P|) − ln M − γ) :", OUT["rosen_terme"])
print("\n## Paires (f, f + h) : comptées / prévues S_q(h) q^n / n²")
for q in QS:
    print(f"  q = {q}")
    for r in TAB[q]:
        if r["n"] < 3: continue
        pl = r["pellet"]
        print(f"    n = {r['n']:>2}  π = {r['pi']:>10} (Gauss {r['gauss']})  h=1 : {r['paires']['1']:>9} / {r['prevues']['1']:12.1f} = {r['rapports']['1']:.4f}"
              f"  h=T : {r['rapports']['T']:.4f}  h=T²+T : {r['rapports']['T2+T']:.4f}  h=2 : {r['paires']['2']}"
              f"  Chowla : {r['chowla1_norm']:+.6f}" + (f"  Pellet {pl}" if pl else "") + f"  ({r['temps']:.1f} s)")
print("\n## Seuil de Sawin et Shusterman (q > 685 090 p²) : plus petite puissance couverte :", OUT["seuil_SS"])
print("\n## Entiers : M(x) et C(x) = Σ μ(n)μ(n+1)")
for z in OUT["entiers"]:
    print(f"  x = {z['x']:>12} : M = {z['M']:>8}  C = {z['C']:>8}  C/x = {z['C_norm']:+.2e}")
tc = OUT["terme_constant"]
print(f"\n## Le terme constant (q = 13, f = {tc['f']}) : D_f(c) de degré {tc['degre_Dc']}, racines {tc['racines_Dc']}")
for l in tc["lignes"]:
    print(f"  c = {l['c']:>2} : facteurs {l['degres']}  μ = {l['mu']:+d}  χ(disc) = {l['chi']:+d}  (−1)^5 χ = {l['pellet']:+d}")
print("  Σ_c μ(f + c) μ(f + c + 1) =", tc["chowla_c"])

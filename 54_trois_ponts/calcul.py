# -*- coding: utf-8 -*-
"""Les cribles MS, encart VI : trois ponts (la roue 24 et Euclide, le crible des gardiens de Mersenne, la montée de Collatz).
Calcule toutes les données de l'encart, les écrit dans resultats/calcul.json et imprime un résumé.
Usage : python3 calcul.py > resultats/calcul.txt   (une dizaine de secondes ; 600 Mo de mémoire)"""
import math, json, sys, time, os
ICI = os.path.dirname(os.path.abspath(__file__))
import numpy as np
from sympy import isprime, primerange, factorint, totient

t0 = time.time()
OUT = {}

def crible(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if s[p]: s[p * p::p] = False
    return s

X = 10 ** 7
S = crible(6 * X + 2)
print("crible", round(time.time() - t0, 1), file=sys.stderr)

# ======================================================================= P : marches et Euclide
def vivantes(m): return [a for a in range(1, m + 1) if math.gcd(a, m) == 1] if m > 1 else [1]
def euclide(m): return [a for a in vivantes(m) if (a * a - 1) % m == 0]
def marches(m): return sorted({a * a % m if m > 1 else 0 for a in vivantes(m)})

roues = []
for m in (6, 8, 12, 24, 30, 48, 60, 120, 210, 2310, 30030):
    phi = len(vivantes(m)); E = len(euclide(m)); Cm = len(marches(m))
    assert Cm * E == phi
    roues.append(dict(m=m, phi=phi, E=E, C=Cm))
OUT["roues"] = roues
OUT["une_colonne"] = [m for m in range(1, 10001) if len(marches(m)) == 1]
OUT["euclide30"] = euclide(30); OUT["marches30"] = marches(30)
OUT["euclide210"] = euclide(210); OUT["marches210"] = marches(210)
# paquets : les colonnes vivantes qui envoient leur marche au même endroit
OUT["paquets30"] = {str(c): [a for a in vivantes(30) if a * a % 30 == c] for c in marches(30)}
OUT["paquets210"] = {str(c): [a for a in vivantes(210) if a * a % 210 == c] for c in marches(210)}
# l'escalier du MS-30 : colonne de p et colonne de sa marche
OUT["escalier30"] = [(p, p % 30, p * p % 30, p * p) for p in primerange(7, 62)]
# part des marches en colonne 1, premiers jusqu'à X
pr = np.nonzero(S[:X + 1])[0]
part = {}
for m in (24, 30, 210, 2310):
    q = pr[np.gcd(pr, m) == 1].astype(np.int64)
    part[str(m)] = [int(len(q)), int(np.sum((q * q) % m == 1)), len(euclide(m)) / len(vivantes(m))]
OUT["part_col1"] = part
print("P", time.time() - t0, file=sys.stderr)

# ======================================================================= Q : gardiens de Mersenne
def colonne_c(l): return 2 * l + 1 if l % 4 == 3 else 6 * l + 1

def gardien(l):
    M = (1 << l) - 1
    if isprime(M): return M
    # candidats q = 2kl + 1 rangés par ordre croissant, q ≡ ±1 (mod 8)
    k = 1
    while k < 10 ** 6:
        q = 2 * k * l + 1
        if q % 8 in (1, 7) and pow(2, l, q) == 1: return q
        k += 1
    return min(factorint(M))

tabQ = []
for l in primerange(3, 128):
    M = (1 << l) - 1
    g = gardien(l)
    c = colonne_c(l)
    assert (g - 1) % (2 * l) == 0 and g % 8 in (1, 7)
    col = 1 if g % (8 * l) == 1 else g % (8 * l)
    assert col in (1, c)
    assert M % (8 * l) == c                     # M_l lui-même est en colonne c_l
    k = (g - 1) // (2 * l)
    if g == M: statut = "premier"
    elif g == 2 * l + 1: statut = "Euler"
    elif g == 6 * l + 1: statut = "Gauss"
    else: statut = ""
    tabQ.append(dict(l=l, mod4=l % 4, c=c, g=g, k=k, col=col, statut=statut, Mprime=(g == M),
                     sqrtM_ok=(g == M or g * g <= M)))
OUT["tabQ"] = tabQ
print("Q tab", time.time() - t0, file=sys.stderr)

# Euler et Gauss jusqu'à X ; Gauss vérifié par la forme x² + 27y² pour l < 10^6
def forme27(q):
    y = 1
    while 27 * y * y < q:
        r = q - 27 * y * y; s = math.isqrt(r)
        if s * s == r: return (s, y)
        y += 1
    return None

eul = dict(n3=0, ok3=0, n1=0, plus1=0)          # l ≡ 3 : 2l+1 divise M_l ; l ≡ 1 : 2l+1 divise 2^l + 1
gau = dict(n=0, divise=0, forme_ok=0, forme_test=0)
sg = dict(n=0, divise_R3=0)
for l in pr[pr >= 5]:
    l = int(l)
    q = 2 * l + 1
    if S[q]:
        sg["n"] += 1
        if pow(3, l, q) == 1: sg["divise_R3"] += 1
        if l % 4 == 3:
            eul["n3"] += 1; eul["ok3"] += pow(2, l, q) == 1
        else:
            eul["n1"] += 1; eul["plus1"] += pow(2, l, q) == q - 1
    if l % 4 == 1:
        q6 = 6 * l + 1
        if S[q6]:
            gau["n"] += 1
            d = pow(2, l, q6) == 1
            gau["divise"] += d
            if l < 10 ** 6:
                gau["forme_test"] += 1
                gau["forme_ok"] += (forme27(q6) is not None) == d
OUT["euler"] = eul; OUT["gauss"] = gau; OUT["sg_R3"] = sg
print("Euler Gauss", time.time() - t0, file=sys.stderr)

# comptes des premières cases et prévisions (Hardy–Littlewood ; 1/3 pour le reste cubique, Chebotarev)
C2 = 0.6601618158468696
def integrale(X, a):
    # ∫_2^X dt / (ln t · ln(a t + 1)), par la méthode des trapèzes sur une grille logarithmique
    u = np.linspace(math.log(2), math.log(X), 400001)
    t = np.exp(u)
    f = t / (np.log(t) * np.log(a * t + 1))
    tr = getattr(np, 'trapezoid', None) or np.trapz
    return float(tr(f, u))
compt = []
for Xi in (10 ** 5, 10 ** 6, 10 ** 7):
    e3 = g1 = 0
    for l in pr[(pr >= 5) & (pr <= Xi)]:
        l = int(l)
        if l % 4 == 3 and S[2 * l + 1]: e3 += 1
        if l % 4 == 1 and S[6 * l + 1] and pow(2, l, 6 * l + 1) == 1: g1 += 1
    compt.append(dict(X=Xi, euler=e3, prev_euler=C2 * integrale(Xi, 2),
                      gauss=g1, prev_gauss=2 * C2 / 3 * integrale(Xi, 6)))
OUT["comptes"] = compt
print("comptes", time.time() - t0, file=sys.stderr)

# chaînes de Cunningham (première espèce), départ < 10^6 : chaque maillon ≡ 3 (mod 4) non final, > 3,
# a pour gardien de Mersenne le maillon suivant
def estp(n): return bool(S[n]) if n <= 6 * X + 2 else isprime(n)
chaines = []; verif = 0; echec = 0
for p in pr[pr < 10 ** 6]:
    p = int(p)
    h = (p - 1) // 2
    if p > 2 and h >= 2 and S[h]:
        continue                                  # p n'est pas un premier maillon
    ch = [p]
    while estp(2 * ch[-1] + 1):
        ch.append(2 * ch[-1] + 1)
    for i in range(len(ch) - 1):
        a, b = ch[i], ch[i + 1]
        if a % 4 == 3 and a > 3:
            verif += 1
            echec += pow(2, a, b) != 1
    if len(ch) >= 5: chaines.append(ch)
OUT["chaines_longues"] = [c for c in chaines if len(c) >= 6][:6] + [chaines[0]]
OUT["chaines_nb5"] = len(chaines)
OUT["chaines_verif"] = [verif, echec]

# les 52 exposants de Mersenne connus
EXPO = [2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279, 2203, 2281, 3217, 4253, 4423, 9689, 9941,
        11213, 19937, 21701, 23209, 44497, 86243, 110503, 132049, 216091, 756839, 859433, 1257787, 1398269,
        2976221, 3021377, 6972593, 13466917, 20996011, 24036583, 25964951, 30402457, 32582657, 37156667,
        42643801, 43112609, 57885161, 74207281, 77232917, 82589933, 136279841]
assert len(EXPO) == 52
mers = []
for l in EXPO:
    suiv = isprime(2 * l + 1); prec = (l - 1) // 2 >= 2 and isprime((l - 1) // 2)
    mers.append(dict(l=l, mod4=l % 4, sg=suiv, apres=prec))
OUT["mersenne_sg"] = [d["l"] for d in mers if d["sg"]]
OUT["mersenne_apres"] = [d["l"] for d in mers if d["apres"]]
OUT["mersenne_3mod4_sg"] = [d["l"] for d in mers if d["sg"] and d["mod4"] == 3]
OUT["mersenne_mod4"] = [sum(1 for d in mers if d["l"] % 4 == r) for r in (1, 3)]
print("Q fin", time.time() - t0, file=sys.stderr)

# ======================================================================= R : montée de Collatz
def T(x): return (3 * x + 1) // 2 if x % 2 else x // 2
def v2(n): return (n & -n).bit_length() - 1
ok_a = True
for x in range(1, 2 * 10 ** 6, 2):
    v = v2(x + 1); m = (x + 1) >> v
    y = x; mont = 0
    while y % 2: y = T(y); mont += 1
    if mont != v or y != 3 ** v * m - 1: ok_a = False; break
OUT["loi_montee_2e6"] = ok_a
ok_b = True
for l in range(1, 400):
    y = (1 << l) - 1
    for _ in range(l): y = T(y)
    if y != 3 ** l - 1: ok_b = False
    if l % 2 == 1 and l >= 3 and T(y) != (3 ** l - 1) // 2: ok_b = False
OUT["repunit_400"] = ok_b
def vol(x, n):
    out = [x]
    for _ in range(n): out.append(T(out[-1]))
    return out
OUT["vol31"] = vol(31, 6)
OUT["vol2047"] = vol(2047, 12)
R3 = lambda l: (3 ** l - 1) // 2
ex = []
for l in (3, 5, 7, 11, 13, 23, 29, 41, 53, 83, 89):
    q = 2 * l + 1
    ex.append(dict(l=l, R3=R3(l), q=q, q_prime=isprime(q), q_div_R3=R3(l) % q == 0, q_div_M=((1 << l) - 1) % q == 0,
                   q_div_Mplus=((1 << l) + 1) % q == 0, col24=q % 24,
                   fact_R3=str(factorint(R3(l))) if l <= 29 else ""))
OUT["exemples_R3"] = ex
# chaînes en binaire : uns de queue = montées, atterrissage 3^v m − 1
def lecture(x):
    v = v2(x + 1); m = (x + 1) >> v
    return dict(x=x, bin=bin(x)[2:], v=v, m=m, atterr=3 ** v * m - 1)
OUT["chaine2"] = [lecture(x) for x in (2, 5, 11, 23, 47)]
OUT["chaine89"] = [lecture(x) for x in (89, 179, 359, 719, 1439, 2879)]
# les tiroirs de l'encart V, relus comme montées supplémentaires
T53 = os.path.join(ICI, '..', '53_ce_que_la_poussiere_tranche', 'resultats', 'tiroirs.json')
OUT["tiroirs"] = json.load(open(T53)) if os.path.exists(T53) else {"tiroirs": []}
print("R", time.time() - t0, file=sys.stderr)

json.dump(OUT, open(os.path.join(ICI, 'resultats', 'calcul.json'), 'w'), ensure_ascii=False, indent=1, default=int)

# ----------------------------------------------------------------------- résumé lisible
def f(n): return f"{n:,}".replace(",", "\u202f")
print("# Encart VI : trois ponts. Résumé des calculs (détail dans resultats/calcul.json)")
print("\n## P. Marches et colonnes d'Euclide : C(m) × E(m) = φ(m)")
print("roue        φ(m)   E(m)   C(m)")
for r in OUT["roues"]:
    print(f"{r['m']:>6} {r['phi']:>9} {r['E']:>6} {r['C']:>6}")
print("roues de largeur ≤ 10 000 où toutes les marches tiennent dans une colonne :", OUT["une_colonne"])
print("MS-30 : colonnes d'Euclide", OUT["euclide30"], "; colonnes de marches", OUT["marches30"], "; paquets", OUT["paquets30"])
print("MS-210 : colonnes de marches", OUT["marches210"])
print("part des premiers ≤ 10^7 dont la marche tombe en colonne 1 (comptés, en colonne 1, prévu E/φ) :")
for m, (n, n1, e) in OUT["part_col1"].items():
    print(f"  roue {m:>5} : {f(n)} premiers, {f(n1)} en colonne 1, soit {n1 / n:.5f} (prévu {e:.5f})")
print("\n## Q. Le crible des gardiens de Mersenne")
print("  l  l%4      c_l   gardien g(l)                          k   colonne  lecture")
for r in OUT["tabQ"]:
    g = r["g"]; gs = str(g) if len(str(g)) <= 20 else f"M_{r['l']} ({len(str(g))} chiffres)"
    print(f"{r['l']:>3} {r['mod4']:>4} {r['c']:>8}   {gs:<30} {r['k'] if not r['Mprime'] or r['l'] in (3, 5) else '-':>12}   "
          f"{'1' if r['col'] == 1 else 'c':>5}    {r['statut'] or ('premier' if r['Mprime'] else '')}")
e, g = OUT["euler"], OUT["gauss"]
print(f"Euler (5 ≤ l ≤ 10^7) : {f(e['ok3'])} cas l ≡ 3 (mod 4) sur {f(e['n3'])} où 2l+1 divise M_l ; "
      f"miroir : 2l+1 divise 2^l + 1 dans {f(e['plus1'])} cas l ≡ 1 (mod 4) sur {f(e['n1'])}")
print(f"Gauss (l ≡ 1 mod 4, 6l+1 premier, l ≤ 10^7) : {f(g['divise'])} gardiens sur {f(g['n'])} ({100 * g['divise'] / g['n']:.2f} %) ; "
      f"forme x² + 27y² vérifiée sur {f(g['forme_ok'])} cas l < 10^6 sur {f(g['forme_test'])}")
print("premières cases, comptées et prévues :")
for c in OUT["comptes"]:
    print(f"  l ≤ {c['X']:>9} : Euler {f(c['euler'])} (prévu {c['prev_euler']:.1f}) ; Gauss {f(c['gauss'])} (prévu {c['prev_gauss']:.1f})")
print(f"chaînes de Cunningham partant sous 10^6 : {OUT['chaines_nb5']} de longueur ≥ 5 ; maillons de reste 3 gardés par le suivant : "
      f"{f(OUT['chaines_verif'][0])}, échecs : {OUT['chaines_verif'][1]}")
print("exemples de chaînes :", OUT["chaines_longues"][:3])
print("exposants de Mersenne connus (52) de Sophie Germain :", OUT["mersenne_sg"], "; dont ≡ 3 (mod 4) :", OUT["mersenne_3mod4_sg"])
print("exposants qui suivent un premier dans une chaîne :", OUT["mersenne_apres"], "; classes 1 et 3 (mod 4) :", OUT["mersenne_mod4"])
print("\n## R. La montée de Collatz")
print("loi de la montée vérifiée pour les impairs < 2·10^6 :", OUT["loi_montee_2e6"], "; vol des répunits pour l < 400 :", OUT["repunit_400"])
print("vol de 31 :", OUT["vol31"])
print("vol de 2047 :", OUT["vol2047"])
s3 = OUT["sg_R3"]
print(f"2l+1 divise R3(l) = (3^l − 1)/2 pour {f(s3['divise_R3'])} premiers de Sophie Germain 5 ≤ l ≤ 10^7 sur {f(s3['n'])}")
for x in OUT["exemples_R3"]:
    print(f"  l = {x['l']:>2} : q = {x['q']} premier {x['q_prime']}, colonne {x['col24']} de la roue 24 ; q | R3 {x['q_div_R3']}, "
          f"q | M_l {x['q_div_M']}, q | 2^l + 1 {x['q_div_Mplus']} {('; R3 = ' + x['fact_R3']) if x['fact_R3'] else ''}")
for nom in ("chaine2", "chaine89"):
    print(nom + " :", [(c["x"], c["bin"], c["v"], c["atterr"]) for c in OUT[nom]])
print("fini", time.time() - t0, file=sys.stderr)

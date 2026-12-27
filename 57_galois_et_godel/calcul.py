# -*- coding: utf-8 -*-
"""Encart IX des Cribles MS : Galois et Gödel. Calculs.
Usage : python3 calcul.py
Lit resultats/kw_1e7.txt (kw.c), resultats/selberg_1e8.txt et resultats/selberg_1e8_d1000.txt (selberg.c),
et les comptes de F_q[T] du dossier 56 (../56_loi_j_dans_fq/resultats/fq_*.txt) ; écrit resultats/calcul.json et calcul.txt."""
import json, math, time, re, itertools
import numpy as np
from math import gcd, isqrt
from sympy import primerange, isprime, factorint, divisors, mobius, totient, n_order

OUT = {}
t0 = time.time()

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]: s[i * i::i] = False
    return s

X7 = 10 ** 7
S7 = sieve(X7)
P7 = np.nonzero(S7)[0]

# ---------------------------------------------------------------- X (a), (c), (d) : les colonnes sont un groupe
def unites(N): return [a for a in range(1, N) if gcd(a, N) == 1]
groupes = []
PR = list(primerange(2, 50))
for k in range(2, 7):
    N = math.prod(PR[:k]); G = unites(N)
    E = [a for a in G if a * a % N == 1]                      # colonnes d'Euclide : 2-torsion
    S = sorted({a * a % N for a in G})                          # colonnes des carrés
    facteurs = [p - 1 for p in PR[1:k]]                        # C_(p-1), p impair <= p_k
    # carrés des premiers p > p_k, p < 10^7
    pp = P7[P7 > PR[k - 1]].astype(np.int64)
    r = (pp * pp) % N
    cols, cnt = np.unique(r, return_counts=True)
    ok = set(cols.tolist()) <= set(S)
    groupes.append(dict(N=N, k=k, phi=len(G), cycliques=facteurs, euclide=len(E), carres=len(S),
                        produit=len(E) * len(S), carres_liste=S if N <= 210 else None,
                        euclide_liste=E if N <= 210 else None,
                        marches_dans_carres=bool(ok), colonnes_touchees=len(cols),
                        ecart_max_parts=float(np.max(np.abs(cnt / cnt.sum() * len(S) - 1))), n_carres=int(cnt.sum())))
OUT["groupes"] = groupes
# MS-30 : C2 x C4 engendré par 7 (ordre 4) et 11 (ordre 2)
OUT["ms30"] = dict(ordre7=int(n_order(7, 30)), ordre11=int(n_order(11, 30)),
                   ligne1=[pow(7, j, 30) for j in range(4)], ligne2=[11 * pow(7, j, 30) % 30 for j in range(4)],
                   carres_premiers=[(p, p * p % 30) for p in primerange(7, 60)])

# ---------------------------------------------------------------- X (b) : les rayons et les entiers d'Eisenstein
p1 = P7[(P7 % 6 == 1)].astype(np.int64)
p5 = P7[(P7 % 6 == 5)].astype(np.int64)
rest = p1.copy(); xs = np.zeros_like(p1); ys = np.zeros_like(p1); trouve = np.zeros(len(p1), dtype=bool)
for y in range(0, isqrt(X7 // 3) + 2):
    s = p1 - 3 * y * y
    m = (s >= 0) & (~trouve)
    if not m.any(): continue
    r = np.sqrt(np.where(m, s, 0)).astype(np.int64)
    for dr in (-1, 0, 1):
        rr = r + dr
        hit = m & (rr >= 0) & (rr * rr == s)
        xs[hit] = rr[hit]; ys[hit] = y; trouve |= hit; m &= ~hit
def r_eis(n):
    c = 0
    B = isqrt(4 * n // 3) + 2
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            if a * a - a * b + b * b == n: c += 1
    return c
OUT["eisenstein"] = dict(premiers_rayon_plus=int(len(p1)), tous_representes=bool(trouve.all()),
                         premiers_rayon_moins=int(len(p5)),
                         exemples=[(int(p), int(x + y), int(2 * y)) for p, x, y in zip(p1[:8], xs[:8], ys[:8])],
                         r12=all(r_eis(p) == 12 for p in primerange(7, 1200) if p % 6 == 1),
                         r0=all(r_eis(p) == 0 for p in primerange(5, 1200) if p % 6 == 5))
# vérification a² − ab + b² = p pour les exemples
for p, a, b in OUT["eisenstein"]["exemples"]: assert a * a - a * b + b * b == p

# ---------------------------------------------------------------- X (e), (f) : ce qu'une roue lit (kw.c)
kw = open("resultats/kw_1e7.txt").read()
freq = {}
for m in re.finditer(r"FREQ (\S+) n (\d+) nu0 (\d+) nu1 (\d+) nu2 (\d+) nu3 (\d+) moyenne ([\d.]+)", kw):
    f, n, a0, a1, a2, a3, moy = m.groups()
    freq[f] = dict(n=int(n), nu=[int(a0), int(a1), int(a2), int(a3)], moyenne=float(moy))
roues = {}
for m in re.finditer(r"ROUE (\S+) plus_petite (\d+) nombre_ok (\d+) :([\d ]*)", kw):
    f, pp_, nok, lst = m.groups()
    roues[f] = dict(plus_petite=int(pp_), nombre=int(nok), liste=[int(v) for v in lst.split()])
rayon = [(int(a), int(b)) for a, b in re.findall(r"(\d+):(-?\d)", kw.split("RAYON+")[1])]
OUT["kronecker_weber"] = dict(borne=X7, largeur_max=1000, freq=freq, roues=roues,
                              rayon_plus_cube=[p for p, v in rayon if v == 3][:24],
                              rayon_plus=rayon[:40])

# ---------------------------------------------------------------- X : le gardien de Mersenne 6ℓ + 1 (théorème Q)
cas = []
for l in primerange(5, 200000):
    if l % 4 == 1 and isprime(6 * l + 1):
        q = 6 * l + 1
        g = pow(2, l, q) == 1
        cube = pow(2, (q - 1) // 3, q) == 1
        cas.append((l, g, cube))
def forme27(q):
    for y in range(0, isqrt(q // 27) + 1):
        s = q - 27 * y * y
        if isqrt(s) ** 2 == s: return True
    return False
OUT["mersenne_gardien"] = dict(n=len(cas), accord=all(g == c for _, g, c in cas),
                               gardiens=sum(1 for _, g, _ in cas if g),
                               forme27=all(forme27(6 * l + 1) == g for l, g, _ in cas[:4000]),
                               premiers=[(l, g) for l, g, _ in cas[:12]])

# ---------------------------------------------------------------- Y (a) : les fantômes de la marche de Hasse
def puissance_premiere(n):
    f = factorint(n); return len(f) == 1
def classe(n):
    if isprime(n): return "premier"
    if puissance_premiere(n): return "corps"
    return "fantome"
marche = {n: classe(n) for n in range(26, 49)}
tot = dict(premier=0, corps=0, fantome=0, marches=0)
liste_corps = []
for m in range(6, 2401, 6):
    if isprime(m - 1) and isprime(m + 1):
        tot["marches"] += 1
        for n in range((m - 1) ** 2 + 1, (m + 1) ** 2):
            c = classe(n); tot[c] += 1
            if c == "corps": liste_corps.append(n)
OUT["hasse"] = dict(marche_25_49=marche, totaux=tot, corps=liste_corps[:30])

# ---------------------------------------------------------------- Y (b) : les orbites de Frobenius dans F_9
F9 = [(a, b) for a in range(3) for b in range(3)]                 # a + b i, i² = −1
def mul9(u, v): return ((u[0] * v[0] - u[1] * v[1]) % 3, (u[0] * v[1] + u[1] * v[0]) % 3)
def frob(u): return mul9(mul9(u, u), u)
vus, orbites = set(), []
for u in F9:
    if u in vus: continue
    o = [u]; w = frob(u)
    while w != u: o.append(w); w = frob(w)
    vus |= set(o); orbites.append(o)
def poly_orbite(o):        # polynôme minimal sur F_3 : ∏ (T − α)
    if len(o) == 1: return [(-o[0][0]) % 3, 1]
    a, b = o                # (T − a)(T − b) = T² − (a + b)T + ab
    s = ((a[0] + b[0]) % 3, (a[1] + b[1]) % 3); pr = mul9(a, b)
    assert s[1] == 0 and pr[1] == 0
    return [pr[0], (-s[0]) % 3, 1]
OUT["f9"] = dict(orbites=[[f"{a}+{b}i" for a, b in o] for o in orbites], polynomes=[poly_orbite(o) for o in orbites])

def gauss(q, n): return sum(int(mobius(d)) * q ** (n // d) for d in divisors(n)) // n
verif = []
for q in (3, 5, 7, 11, 13):
    rows = {}
    for line in open(f"../56_loi_j_dans_fq/resultats/fq_{q}.txt"):
        m = re.search(r"q (\d+) n (\d+) pi (\d+)", line)
        if m: rows[int(m.group(2))] = int(m.group(3))
    rows[1] = q
    for n in sorted(rows):
        if all(d in rows for d in divisors(n)):
            verif.append(dict(q=q, n=n, somme=sum(d * rows[d] for d in divisors(n)) == q ** n, gauss=rows[n] == gauss(q, n)))
OUT["gauss"] = dict(nverif=len(verif), tout_ok=all(v["somme"] and v["gauss"] for v in verif),
                    exemple=dict(q=3, n=12, pi=gauss(3, 12), diviseurs=len(divisors(12))))

# Legendre : nombre de termes de la formule de l'horloge (théorème A)
def Q_sansfacteur(y):
    return sum(int(mobius(d)) * (y // (d * d)) for d in range(1, isqrt(y) + 1))
leg = []
for e in (4, 6, 8):
    x = 10 ** e; r = isqrt(x)
    Sx = sieve(x) if e < 8 else None
    if e == 8:
        Sx = sieve(x)
    pr = np.nonzero(Sx)[0]
    sf = np.ones(r + 1, dtype=bool); sf[0] = False
    for p in pr[pr <= isqrt(r)]: sf[p * p::p * p] = False
    Qc = np.cumsum(sf)                                          # Q(y) pour y <= √x
    grands = pr[pr > r]
    non_nuls = Q_sansfacteur(x) - int(Qc[x // grands].sum())
    pis = int((pr <= r).sum())
    leg.append(dict(x=x, pi_racine=pis, termes_formels=f"2^{pis}", chiffres=len(str(2 ** pis)), non_nuls=int(non_nuls)))
    del Sx
OUT["legendre_termes"] = leg

# ψ(x) − x dans ℤ, à comparer à Σ d π(d) = q^n dans F_q[T]
lp = np.zeros(X7 + 1)
for p in P7:
    pk = int(p)
    while pk <= X7: lp[pk] = math.log(int(p)); pk *= int(p)
psi = {10 ** e: float(lp[:10 ** e + 1].sum()) for e in (3, 4, 5, 6, 7)}
OUT["psi"] = {str(k): dict(psi=v, ecart=v - k) for k, v in psi.items()}

# ---------------------------------------------------------------- Z (a) : la roue est un codage de Gödel
mots = {n: (n % 2, n % 3, n % 5) for n in range(30)}
c = next(c for c in range(7 * 13 * 19) if c % 7 == 1 and c % 13 == 2 and c % 19 == 3)
OUT["godel"] = dict(case23=mots[23], vivantes=[n for n in range(30) if all(mots[n])],
                    modules=[1 + (i + 1) * 6 for i in range(3)], produit=7 * 13 * 19, c=c,
                    decodage=[c % (1 + (i + 1) * 6) for i in range(3)],
                    korselt=all((1729 - 1) % (p - 1) == 0 for p in (7, 13, 19)),
                    chernick=[(k, (6 * k + 1) * (12 * k + 1) * (18 * k + 1)) for k in range(1, 60)
                              if isprime(6 * k + 1) and isprime(12 * k + 1) and isprime(18 * k + 1)][:5])

# ---------------------------------------------------------------- Z (c) : les deux mondes de Selberg (selberg.c)
sb = open("resultats/selberg_1e8.txt").read()
Ls = {int(a): int(b) for a, b in re.findall(r"^L (\d+) (-?\d+)$", sb, flags=re.M)}
Ad = [dict(d=int(d), base=float(b), plus=int(float(p)), moins=int(float(m)))
      for d, b, p, m in re.findall(r"A d (\d+) X/d ([\d.]+) plus ([\d.]+) moins ([\d.]+)", sb)]
mx = re.search(r"MAXDEV nsf (\d+) plus ([\de.+-]+) \(d=(\d+)\) moins ([\de.+-]+)", sb)
mx1000 = re.search(r"MAXDEV nsf (\d+) plus ([\de.+-]+) \(d=(\d+)\) moins ([\de.+-]+)", open("resultats/selberg_1e8_d1000.txt").read())
OUT["selberg"] = dict(X=10 ** 8, L=Ls, Ad=sorted(Ad, key=lambda z: z["d"]),
                      maxdev_d1000=dict(nsf=int(mx1000.group(1)), plus=float(mx1000.group(2)), moins=float(mx1000.group(4))),
                      maxdev=dict(nsf=int(mx.group(1)), plus=float(mx.group(2)), moins=float(mx.group(4))),
                      premiers_moins=int(re.search(r"monde_moins (\d+)", sb).group(1)))

# ---------------------------------------------------------------- Z (g) : PRIMEGAME de Conway
FR = [(17, 91), (78, 85), (19, 51), (23, 38), (29, 33), (77, 29), (95, 23), (77, 19), (1, 17), (11, 13), (13, 11),
      (15, 14), (15, 2), (55, 1)]
BASE = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
def vec(n):
    v = [0] * len(BASE)
    for i, p in enumerate(BASE):
        while n % p == 0: n //= p; v[i] += 1
    assert n == 1
    return v
PROG = [(vec(a), vec(b)) for a, b in FR]
etat = vec(2); pas = 0; trouves = []; t1 = time.time()
while len(trouves) < 30 and time.time() - t1 < 120:
    for num, den in PROG:
        if all(etat[i] >= den[i] for i in range(10)):
            for i in range(10): etat[i] += num[i] - den[i]
            break
    pas += 1
    if all(etat[i] == 0 for i in range(1, 10)):
        trouves.append((etat[0], pas))
OUT["primegame"] = dict(puissances=trouves, tous_premiers=all(isprime(e) for e, _ in trouves),
                        dans_l_ordre=[e for e, _ in trouves] == list(primerange(2, 1000))[:len(trouves)])

OUT["temps"] = round(time.time() - t0, 1)
json.dump(OUT, open("resultats/calcul.json", "w"), ensure_ascii=False, indent=1)

# ---------------------------------------------------------------- résumé lisible
with open("resultats/calcul.txt", "w") as f:
    for g in groupes:
        f.write(f"MS-{g['N']}: phi={g['phi']} = prod C_{g['cycliques']} ; Euclide {g['euclide']} x carrés {g['carres']} = {g['produit']} ; "
                f"carrés de premiers dans les colonnes de carrés : {g['marches_dans_carres']} ({g['colonnes_touchees']} colonnes, écart max des parts {g['ecart_max_parts']:.4f} sur {g['n_carres']})\n")
    f.write(f"Eisenstein : {OUT['eisenstein']}\n")
    f.write(f"Kronecker–Weber : {json.dumps(OUT['kronecker_weber']['roues'])}\n{json.dumps(freq)}\n")
    f.write(f"Mersenne 6l+1 : {OUT['mersenne_gardien']}\n")
    f.write(f"Hasse : {OUT['hasse']['totaux']} corps {OUT['hasse']['corps'][:12]}\n")
    f.write(f"F9 : {OUT['f9']}\nGauss : {OUT['gauss']}\nLegendre : {leg}\npsi : {OUT['psi']}\n")
    f.write(f"Gödel : {OUT['godel']}\nSelberg : {OUT['selberg']['maxdev']} {OUT['selberg']['L']}\n")
    f.write(f"PRIMEGAME : {trouves}\n")
print(open("resultats/calcul.txt").read())
print("temps", OUT["temps"])

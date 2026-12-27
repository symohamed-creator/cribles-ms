"""
colonnes.py
Les cribles MS, partie 4, encart III : l'escalier fin.
Mohamed Sy, décembre 2026. Licence MIT.

Lit le fichier écrit par tranches.c et étudie les colonnes vides des cribles
MS-30, MS-210, MS-2310 et MS-30030 dans les tranches ]n², (n + 1)²[, n >= 2
(loi H de l'encart : chaque colonne finit par avoir un premier dans chaque tranche).
  1. Pour chaque crible : nombre de tranches avec une colonne vide, dernier échec.
  2. MS-30 : toutes les tranches en échec et leurs colonnes vides ; colonnes les
     plus souvent vides ; comptes par colonne de la dernière tranche en échec.
  3. Colonne vide du dernier échec du MS-210 et du MS-2310 (recalculée par un
     petit crible pour le MS-2310).
  4. Loi des colonnes vides : P(colonne vide) ≈ exp(-g λ), où
     λ = (2n + 1) / (φ(N) ln(n² + n)) est le nombre de premiers attendu dans une
     colonne. Sur chaque fenêtre de tranches, g = -ln(part des colonnes vides) / λ moyen.

Usage : python3 colonnes.py tranches_3e5.bin [resultats/colonnes.json]
Demande numpy.
"""
import json
import math
import sys
from math import gcd

import numpy as np

FICHE = np.dtype([('masque210', '<u8'), ('total', '<u4'), ('plus', '<u4'), ('moins', '<u4'),
                  ('masque30', '<u4'), ('vides30', '<u2'), ('vides210', '<u2'),
                  ('vides2310', '<u2'), ('vides30030', '<u2')])
CRIBLES = (6, 30, 210, 2310, 30030)          # le MS-6 : ses deux colonnes sont les deux rayons
COLONNES = {N: [a for a in range(N) if gcd(a, N) == 1] for N in CRIBLES}
FENETRES = ((3000, 3500), (10000, 10500), (30000, 30500), (100000, 100500),
            (200000, 200500), (290000, 291000))


def lire(chemin):
    """Renvoie (na, fiches) ; la fiche i est celle de la tranche n = na + i."""
    with open(chemin, 'rb') as f:
        tete = f.read(32)
        if len(tete) < 32 or tete[:8] != b'MSTRANCH':
            sys.exit(f"{chemin} : ce n'est pas un fichier écrit par tranches.c")
        na, nb, version = (int(v) for v in np.frombuffer(tete[8:], '<u8'))
        if version != 1:
            sys.exit(f"{chemin} : version {version} inconnue")
        fiches = np.fromfile(f, dtype=FICHE)
    if len(fiches) != nb - na:
        sys.exit(f"{chemin} : {len(fiches)} fiches au lieu de {nb - na}")
    return na, fiches


def premiers_tranche(n):
    """Premiers de ]n², (n + 1)²[ par un petit crible (n >= 2)."""
    lo, hi = n * n, (n + 1) ** 2
    s = np.ones(n + 1, bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    seg = np.ones(hi - lo, bool)
    for p in np.nonzero(s)[0]:
        p = int(p)
        seg[(-lo) % p::p] = False
    return lo + np.nonzero(seg)[0]


def colonnes_du_masque(masque, N):
    return [a for k, a in enumerate(COLONNES[N]) if (int(masque) >> k) & 1]


def main():
    chemin = sys.argv[1] if len(sys.argv) > 1 else 'tranches.bin'
    sortie = sys.argv[2] if len(sys.argv) > 2 else None
    na, t = lire(chemin)
    n = np.arange(na, na + len(t), dtype=np.int64)
    garde = n >= 2
    n, t = n[garde], t[garde]
    n_min, n_max = int(n[0]), int(n[-1])
    vides = {6: (t['plus'] == 0).astype(np.int64) + (t['moins'] == 0),
             30: t['vides30'], 210: t['vides210'], 2310: t['vides2310'], 30030: t['vides30030']}
    res = {'fichier': chemin, 'n_min': n_min, 'n_max': n_max}
    print(f"tranches ]n², (n+1)²[ pour {n_min} <= n <= {n_max}")

    # 1. bilan par crible
    print("\n1. Tranches dont une colonne est vide :")
    bilan = {}
    for N in CRIBLES:
        echec = np.nonzero(vides[N] > 0)[0]
        der = int(n[echec[-1]]) if len(echec) else None
        jusqu_au_bout = der == n_max
        bilan[N] = {'colonnes': len(COLONNES[N]), 'tranches_en_echec': int(len(echec)),
                    'dernier_echec': der, 'echecs_jusqu_a_la_fin': jusqu_au_bout}
        suite = ("encore à la dernière tranche calculée" if jusqu_au_bout
                 else f"dernier échec en n = {der}" if der else "aucun échec")
        print(f"   MS-{N:<5d} ({len(COLONNES[N]):4d} colonnes) : {len(echec):6d} tranches, {suite}"
              + ("  (les deux rayons)" if N == 6 else ""))
    res['bilan'] = bilan

    # 2. MS-30
    i30 = np.nonzero(t['vides30'] > 0)[0]
    echecs30 = [(int(n[i]), colonnes_du_masque(t['masque30'][i], 30)) for i in i30]
    print(f"\n2. MS-30 : les {len(echecs30)} tranches en échec (n : colonnes vides)")
    ligne = []
    for k, c in echecs30:
        ligne.append(f"{k}:{','.join(map(str, c))}")
        if len(ligne) == 8:
            print("   " + "  ".join(ligne))
            ligne = []
    if ligne:
        print("   " + "  ".join(ligne))
    freq = {a: sum(a in c for _, c in echecs30) for a in COLONNES[30]}
    print("   colonne : nombre de tranches où elle est vide")
    print("   " + "  ".join(f"{a}:{freq[a]}" for a in COLONNES[30]))
    res['ms30_echecs'] = echecs30
    res['ms30_frequence_colonne_vide'] = freq
    if echecs30:
        k = echecs30[-1][0]
        pr = premiers_tranche(k)
        comptes = [int((pr % 30 == a).sum()) for a in COLONNES[30]]
        lam = (2 * k + 1) / (8 * math.log(k * k + k))
        print(f"   dernière tranche en échec, {k}² → {k + 1}² : {len(pr)} premiers, "
              f"{len(pr) / 8:.2f} par colonne en moyenne, λ = {lam:.2f} attendus")
        print("   comptes des colonnes " + ", ".join(map(str, COLONNES[30])) + " : " + ", ".join(map(str, comptes)))
        res['ms30_derniere'] = {'n': k, 'premiers': int(len(pr)), 'comptes': comptes, 'lambda': round(lam, 3)}

    # 3. dernier échec du MS-210 et du MS-2310
    print("\n3. Colonne vide du dernier échec :")
    i210 = np.nonzero(t['vides210'] > 0)[0]
    if len(i210) and not bilan[210]['echecs_jusqu_a_la_fin']:
        k = int(n[i210[-1]])
        c = colonnes_du_masque(t['masque210'][i210[-1]], 210)
        print(f"   MS-210  : n = {k}, colonne(s) vide(s) {c}")
        res['ms210_derniere'] = {'n': k, 'colonnes_vides': c}
    i2310 = np.nonzero(t['vides2310'] > 0)[0]
    if len(i2310) and not bilan[2310]['echecs_jusqu_a_la_fin']:
        k = int(n[i2310[-1]])
        pr = premiers_tranche(k)
        touchees = set((pr % 2310).tolist())
        c = [a for a in COLONNES[2310] if a not in touchees]
        lam = (2 * k + 1) / (480 * math.log(k * k + k))
        print(f"   MS-2310 : n = {k}, colonne(s) vide(s) {c} ; {len(pr)} premiers, "
              f"{len(pr) / 480:.2f} par colonne en moyenne, λ = {lam:.2f} attendus")
        res['ms2310_derniere'] = {'n': k, 'colonnes_vides': c, 'premiers': int(len(pr)), 'lambda': round(lam, 3)}

    # 4. loi des colonnes vides
    print("\n4. Loi des colonnes vides : g = -ln(part des colonnes vides) / λ")
    print(f"   {'crible':9s} {'tranches':>17s} {'λ':>6s} {'part vide':>10s} {'Poisson e^-λ':>13s} {'g':>6s}")
    loi = []
    for a, b in FENETRES:
        sel = (n >= a) & (n < b)
        if sel.sum() == 0:
            continue
        x = n[sel].astype(float)
        for N in CRIBLES:
            phi = len(COLONNES[N])
            lam = float(np.mean((2 * x + 1) / (phi * np.log(x * x + x))))
            part = float(vides[N][sel].sum()) / (phi * sel.sum())
            if 0 < part < 1:
                g = -math.log(part) / lam
                loi.append({'fenetre': [a, b], 'crible': N, 'lambda': round(lam, 4), 'part_vide': part,
                            'poisson': math.exp(-lam), 'colonnes_vides_moyenne': round(part * phi, 2),
                            'loi_e-1.2lambda': round(phi * math.exp(-1.2 * lam), 2), 'g': round(g, 4)})
                print(f"   MS-{N:<6d} {a:>7d} à {b - 1:<7d} {lam:6.3f} {part:10.3g} {math.exp(-lam):13.3g} {g:6.3f}")
    res['loi'] = loi

    if sortie:
        with open(sortie, 'w', encoding='utf-8') as f:
            json.dump(res, f, ensure_ascii=False, indent=1)
        print(f"\nécrit : {sortie}")


if __name__ == '__main__':
    main()

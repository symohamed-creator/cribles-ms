"""
seuils.py
Les cribles MS, partie 4, encart III : l'escalier fin.
Mohamed Sy, décembre 2026. Licence MIT.

Lit le fichier écrit par tranches.c et mesure, rayon par rayon (6k + 1 et 6k - 1),
sur les tranches ]n², (n + 1)²[ avec n >= 2 :
  - les tranches dont un rayon est vide (conjecture F : il n'y en a aucune) ;
  - les tranches dont un rayon n'a qu'un premier, et ce premier ;
  - les seuils : à partir de quel n chaque rayon porte toujours au moins m premiers ;
  - le rayon le plus pauvre de chaque décade, rapporté au nombre attendu ;
  - la variance des comptes, rapportée au nombre attendu ;
  - les premières marches p² → q² : premiers de chaque rayon sur la marche,
    et le plus petit compte d'une de ses tranches.
Nombre attendu de premiers sur un rayon de la tranche n : (2n + 1) / (2 ln(n² + n + 1/2)).

Usage : python3 seuils.py tranches_3e5.bin [resultats/seuils.json]
Demande numpy.
"""
import json
import math
import sys

import numpy as np

FICHE = np.dtype([('masque210', '<u8'), ('total', '<u4'), ('plus', '<u4'), ('moins', '<u4'),
                  ('masque30', '<u4'), ('vides30', '<u2'), ('vides210', '<u2'),
                  ('vides2310', '<u2'), ('vides30030', '<u2')])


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


def est_premier(x):
    if x < 2:
        return False
    if x % 2 == 0:
        return x == 2
    d = 3
    while d * d <= x:
        if x % d == 0:
            return False
        d += 2
    return True


def pluriel(k, mot):
    return f"{k} {mot}" + ("s" if k > 1 else "")


def premiers_jusqua(m):
    s = bytearray([1]) * (m + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, int(m ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, m + 1, i)))
    return [i for i in range(m + 1) if s[i]]


def main():
    chemin = sys.argv[1] if len(sys.argv) > 1 else 'tranches.bin'
    sortie = sys.argv[2] if len(sys.argv) > 2 else None
    na, t = lire(chemin)
    n = np.arange(na, na + len(t), dtype=np.int64)
    garde = n >= 2
    n, t = n[garde], t[garde]
    if len(n) == 0:
        sys.exit("aucune tranche avec n >= 2")
    plus = t['plus'].astype(np.int64)
    moins = t['moins'].astype(np.int64)
    mini = np.minimum(plus, moins)
    attendu = (2 * n + 1) / (2 * np.log(n * n + n + 0.5))
    n_max = int(n[-1])
    res = {'fichier': chemin, 'n_min': int(n[0]), 'n_max': n_max}
    print(f"tranches ]n², (n+1)²[ pour {int(n[0])} <= n <= {n_max}")

    # 1. rayons vides
    vides = [(int(k), '+' if p == 0 else '-') for k, p, m in zip(n, plus, moins) if p == 0 or m == 0]
    res['rayons_vides'] = vides
    print(f"\n1. Tranches dont un rayon est vide : {len(vides)}" + (f" {vides[:20]}" if vides else ""))

    # 2. rayons à un seul premier
    seuls = []
    for k in n[mini == 1]:
        k = int(k)
        for r, nom, c in ((1, '+', plus), (5, '-', moins)):
            if c[k - n[0]] == 1:
                p = next(x for x in range(k * k + 1, (k + 1) ** 2) if x % 6 == r and est_premier(x))
                seuls.append((k, nom, p))
    res['un_seul_premier'] = seuls
    print("\n2. Rayons qui n'ont qu'un premier dans leur tranche :")
    for k, nom, p in seuls:
        print(f"   n = {k:3d} : rayon {nom}, seul premier {p}")

    # 3. seuils
    print("\n3. Seuils : chaque rayon porte au moins m premiers dans chaque tranche à partir de n =")
    seuils = {}
    for m in (1, 2, 3, 4, 5, 10, 20, 50, 100, 200, 500, 1000, 2000):
        sous = np.nonzero(mini < m)[0]
        if len(sous) and int(n[sous[-1]]) == n_max:
            seuils[m] = None
            print(f"   m = {m:4d} : pas encore atteint à n = {n_max}")
        else:
            seuils[m] = int(n[sous[-1]]) + 1 if len(sous) else int(n[0])
            print(f"   m = {m:4d} : n = {seuils[m]}")
    res['seuils'] = seuils

    # 4. rayon le plus pauvre par décade
    print("\n4. Rayon le plus pauvre de chaque décade (comptes rapportés au nombre attendu) :")
    rapport = mini / attendu
    pauvres = []
    bornes = [2, 10, 100, 1000, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7]
    for a, b in zip(bornes, bornes[1:]):
        sel = np.nonzero((n >= a) & (n < b))[0]
        if not len(sel):
            continue
        i = sel[np.argmin(rapport[sel])]
        nom = '+' if plus[i] <= moins[i] else '-'
        pauvres.append({'decade': [a, min(b, n_max + 1)], 'n': int(n[i]), 'rayon': nom,
                        'plus': int(plus[i]), 'moins': int(moins[i]),
                        'attendu': round(float(attendu[i]), 2), 'rapport': round(float(rapport[i]), 3)})
        print(f"   {a:>7d} <= n < {min(b, n_max + 1):<7d} : n = {int(n[i]):6d}, rayon {nom}, "
              f"{pluriel(int(min(plus[i], moins[i])), 'premier')} pour {attendu[i]:.1f} attendus (rapport {rapport[i]:.2f})")
    res['rayon_le_plus_pauvre'] = pauvres

    # 5. variance
    print("\n5. Moyenne et variance des comptes d'un rayon, rapportées au nombre attendu :")
    var = []
    for a, b in ((1000, 10 ** 4), (10 ** 4, 10 ** 5), (10 ** 5, n_max + 1)):
        sel = (n >= a) & (n < b)
        if sel.sum() < 100 or a >= b:
            continue
        for nom, c in (('+', plus), ('-', moins)):
            e = attendu[sel]
            moy = float(c[sel].mean() / e.mean())
            v = float(np.var(c[sel] - e) / e.mean())
            var.append({'bloc': [a, b], 'rayon': nom, 'moyenne': round(moy, 4), 'variance': round(v, 3)})
            print(f"   {a:>6d} <= n < {b:<6d} rayon {nom} : moyenne {moy:.4f}, variance {v:.3f}")
    res['variance'] = var

    # 6. marches
    print("\n6. Marches p² → q² : premiers de chaque rayon, et compte minimal d'une tranche de la marche")
    marches = []
    ps = [p for p in premiers_jusqua(n_max + 1) if p >= 2]
    trop_peu = 0
    for p, q in zip(ps, ps[1:]):
        if p < n[0] or q - 1 > n_max:
            continue
        sel = slice(p - int(n[0]), q - int(n[0]))
        cp, cm = int(plus[sel].sum()), int(moins[sel].sum())
        mn = int(mini[sel].min())
        trop_peu += (cp < q - p) or (cm < q - p)
        if len(marches) < 12:
            marches.append({'p': p, 'q': q, 'plus': cp, 'moins': cm, 'min_tranche': mn})
            print(f"   {p:3d}² → {q:3d}² : {pluriel(q - p, 'tranche') + ',':11s} rayon + {cp:4d}, rayon - {cm:4d}, "
                  f"au moins {mn} par rayon et par tranche")
    print(f"   marches où un rayon a moins de q - p premiers : {trop_peu}")
    res['marches'] = marches
    res['marches_sous_q_moins_p'] = trop_peu

    if sortie:
        with open(sortie, 'w', encoding='utf-8') as f:
            json.dump(res, f, ensure_ascii=False, indent=1)
        print(f"\nécrit : {sortie}")


if __name__ == '__main__':
    main()

"""
controle.py
Les cribles MS, partie 4, encart III : l'escalier fin.
Mohamed Sy, décembre 2026. Licence MIT.

Contrôles des deux programmes C, par des calculs indépendants écrits en Python :
un crible d'Ératosthène (numpy) et un Miller–Rabin sur des entiers de taille libre,
avec d'autres bases (les douze premiers nombres premiers, suffisants sous 3·10^23),
donc sans débordement possible.

  1. Primalité (premier_par_rayon -t) : tous les entiers jusqu'à 200 000, des
     composés pièges (pseudo-premiers forts, nombres de Carmichael, produits de
     deux premiers proches de 2^32) et 60 000 entiers tirés au hasard sous 2^64.
  2. Premier premier de chaque rayon (premier_par_rayon -d) pour 2 <= n < 5000,
     et pour les 200 dernières tranches permises, juste sous 2^64.
  3. Résumé de premier_par_rayon : identique sur un cœur et sur plusieurs ;
     écarts records des décades 0 à 5 conformes à l'encart.
  4. tranches : chaque fiche de 1 <= n < 2001 comparée au crible numpy ;
     découpage différent, mêmes fiches ; π(9·10^8) = 46 009 215.
  5. Valeurs de l'encart : n = 14 (197 seul sur le rayon -), dernier échec du
     MS-30 en n = 316 (colonne 17), 67 tranches en échec.

Usage : python3 controle.py     (après compilation : make, ou les lignes gcc du LISEZMOI)
Demande numpy. Durée : une minute environ.
"""
import os
import random
import subprocess
import sys
import tempfile
from math import gcd

import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
PPR = os.path.join(ICI, 'premier_par_rayon')
TRA = os.path.join(ICI, 'tranches')
FICHE = np.dtype([('masque210', '<u8'), ('total', '<u4'), ('plus', '<u4'), ('moins', '<u4'),
                  ('masque30', '<u4'), ('vides30', '<u2'), ('vides210', '<u2'),
                  ('vides2310', '<u2'), ('vides30030', '<u2')])
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
echecs = []


def verdict(nom, ok, detail=''):
    print(f"  {'ok ' if ok else 'ÉCHEC'}  {nom}" + (f" — {detail}" if detail and not ok else ''))
    if not ok:
        echecs.append(nom)


def mr_python(n):
    """Miller–Rabin sur entiers Python ; déterministe pour n < 3,18·10^23 avec ces bases."""
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def crible(m):
    s = np.ones(m + 1, bool)
    s[:2] = False
    for i in range(2, int(m ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def lancer(args, entree=None, env=None):
    r = subprocess.run(args, input=entree, capture_output=True, text=True, env=env)
    if r.returncode != 0:
        sys.exit(f"{' '.join(args)} a échoué :\n{r.stderr}")
    return r.stdout


def lire_tranches(chemin):
    with open(chemin, 'rb') as f:
        tete = f.read(32)
        assert tete[:8] == b'MSTRANCH'
        na, nb, _ = (int(v) for v in np.frombuffer(tete[8:], '<u8'))
        t = np.fromfile(f, dtype=FICHE)
    assert len(t) == nb - na
    return na, t


def premier_du_rayon_python(n, r, est_premier):
    lo, hi = n * n, (n + 1) ** 2
    c = lo + (r - lo) % 6
    if c == lo:
        c += 6
    while c < hi:
        if est_premier(c):
            return c
        c += 6
    return 0


def main():
    for prog in (PPR, TRA):
        if not os.path.exists(prog):
            sys.exit(f"{prog} introuvable : compiler d'abord (make)")
    random.seed(20261227)

    print("1. Primalité sur 64 bits (premier_par_rayon -t)")
    s = crible(200000)
    xs = list(range(200001))
    sortie = lancer([PPR, '-t'], '\n'.join(map(str, xs)) + '\n').split('\n')
    bad = sum(int(l.split()[1]) != int(s[x]) for x, l in zip(xs, sortie))
    verdict("entiers de 0 à 200 000 comparés au crible", bad == 0, f"{bad} désaccords")

    pieges = [2047, 1373653, 25326001, 3215031751, 2152302898747, 3474749660383, 341550071728321,
              3825123056546413051, 561, 1105, 1729, 2465, 2821, 6601, 8911, 41041, 825265, 321197185,
              5394826801, 232250619601, 9746347772161, 407521, 299210837, 407521 * 299210837,
              (2 ** 32 - 5) * (2 ** 32 - 17), (2 ** 32 - 5) ** 2, 2 ** 61 - 1, 2 ** 62 - 57, 2 ** 63 - 25,
              2 ** 64 - 59, 2 ** 64 - 1, 2 ** 64 - 3, 2 ** 64 - 5]
    xs = pieges + [random.getrandbits(64) | 1 for _ in range(30000)] \
        + [random.randrange(2 ** 63, 2 ** 64) | 1 for _ in range(30000)]
    sortie = lancer([PPR, '-t'], '\n'.join(map(str, xs)) + '\n').split('\n')
    bad = [x for x, l in zip(xs, sortie) if int(l.split()[1]) != mr_python(x)]
    verdict(f"{len(pieges)} cas pièges et 60 000 entiers tirés sous 2^64, comparés au Miller–Rabin Python",
            not bad, f"désaccords : {bad[:5]}" if bad else "")

    print("2. Premier premier de chaque rayon (premier_par_rayon -d)")
    s = crible(5000 ** 2)
    sortie = np.array(lancer([PPR, '-d', '2', '5000']).split(), dtype=np.int64).reshape(-1, 3)
    est = lambda x: bool(s[x])
    bad = sum(1 for n, pp, pm in sortie
              if (pp, pm) != (premier_du_rayon_python(int(n), 1, est), premier_du_rayon_python(int(n), 5, est)))
    verdict("2 <= n < 5000 comparés au crible", bad == 0 and len(sortie) == 4998, f"{bad} désaccords")
    n0, n1 = 2 ** 32 - 201, 2 ** 32 - 1
    sortie = np.array(lancer([PPR, '-d', str(n0), str(n1)]).split(), dtype=np.uint64).reshape(-1, 3)
    bad = sum(1 for n, pp, pm in sortie
              if (int(pp), int(pm)) != (premier_du_rayon_python(int(n), 1, mr_python),
                                        premier_du_rayon_python(int(n), 5, mr_python)))
    verdict(f"les 200 dernières tranches permises (nombres jusqu'à {(n1) ** 2})", bad == 0, f"{bad} désaccords")

    print("3. Résumé de premier_par_rayon")
    env1 = dict(os.environ, OMP_NUM_THREADS='1')
    a = lancer([PPR, '2', '1e6'], env=env1)
    b = lancer([PPR, '2', '1e6'])
    verdict("même sortie sur un cœur et sur tous les cœurs (2 <= n < 10^6)", a == b)
    records = {(int(l.split()[1]), l.split()[2]): int(l.split()[3]) for l in a.splitlines() if l.startswith('DECADE')}
    attendus = {(0, '+'): 16, (0, '-'): 7, (1, '+'): 36, (1, '-'): 49, (2, '+'): 138, (2, '-'): 122,
                (3, '+'): 255, (3, '-'): 250, (4, '+'): 478, (4, '-'): 469, (5, '+'): 669, (5, '-'): 670}
    verdict("écarts records des décades 0 à 5 (16/7, 36/49, 138/122, 255/250, 478/469, 669/670)",
            all(records.get(k) == v for k, v in attendus.items()) and 'echecs=0' in a)

    print("4. Crible des tranches (tranches)")
    with tempfile.TemporaryDirectory() as tmp:
        f1 = os.path.join(tmp, 't1.bin')
        lancer([TRA, '1', '2001', f1])
        na, t = lire_tranches(f1)
        P = np.nonzero(crible(2001 ** 2))[0]
        cols = {N: [x for x in range(N) if gcd(x, N) == 1] for N in (30, 210, 2310, 30030)}
        bad = 0
        for i, n in enumerate(range(na, na + len(t))):
            pr = P[(P > n * n) & (P < (n + 1) ** 2)]
            f = t[i]
            ok = (len(pr) == f['total'] and (pr % 6 == 1).sum() == f['plus'] and (pr % 6 == 5).sum() == f['moins'])
            for N, champ in ((30, 'vides30'), (210, 'vides210'), (2310, 'vides2310'), (30030, 'vides30030')):
                touche = set((pr % N).tolist())
                ok &= sum(x not in touche for x in cols[N]) == f[champ]
            ok &= sum(1 << k for k, x in enumerate(cols[30]) if x not in set((pr % 30).tolist())) == f['masque30']
            ok &= sum(1 << k for k, x in enumerate(cols[210]) if x not in set((pr % 210).tolist())) == int(f['masque210'])
            bad += not ok
        verdict("chaque fiche de 1 <= n < 2001 (comptes, rayons, colonnes vides, masques)", bad == 0, f"{bad} désaccords")
        f2, f3, f4 = (os.path.join(tmp, x) for x in ('a.bin', 'b.bin', 'c.bin'))
        lancer([TRA, '1', '30000', f2])
        lancer([TRA, '1', '17000', f3])
        lancer([TRA, '17000', '30000', f4])
        _, A = lire_tranches(f2)
        _, B = lire_tranches(f3)
        _, C = lire_tranches(f4)
        verdict("découpage différent (1–30000 contre 1–17000 + 17000–30000), mêmes fiches",
                np.array_equal(A, np.concatenate([B, C])))
        pi = int(A['total'].sum())
        verdict("π(9·10^8) = 46 009 215", pi == 46009215, "" if pi == 46009215 else f"trouvé {pi}")

        print("5. Valeurs de l'encart")
        d14 = lancer([PPR, '-d', '14', '15']).split()
        verdict("n = 14 : 197 est le seul premier du rayon - (199, 211, 223 sur le rayon +)",
                d14 == ['14', '199', '197'] and A[13]['moins'] == 1 and A[13]['plus'] == 3)
        n = np.arange(1, 30000)
        e30 = n[(A['vides30'] > 0) & (n >= 2)]
        der = int(e30[-1])
        col = [x for k, x in enumerate(cols[30]) if (int(A[der - 1]['masque30']) >> k) & 1]
        verdict("MS-30 : 67 tranches en échec, la dernière en n = 316, colonne 17",
                len(e30) == 67 and der == 316 and col == [17], f"{len(e30)}, n = {der}, colonnes {col}")

    print()
    if echecs:
        print(f"{len(echecs)} contrôle(s) en échec : {echecs}")
        sys.exit(1)
    print("Tous les contrôles sont passés.")


if __name__ == '__main__':
    main()

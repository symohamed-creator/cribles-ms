"""
tiroirs.py
Les cribles MS, partie 4, encart III : l'escalier fin.
Mohamed Sy, décembre 2026. Licence MIT.

Certificat par les tiroirs (conjecture F, point c). Sur un rayon de la tranche
]n², (n + 1)²[, les cases forment une suite de m entiers de 6 en 6. Un gardien p
(premier, 5 <= p <= n) ne divise qu'une case sur p parmi des cases voisines, donc
en raye au plus ⌈m/p⌉. Si la somme des ⌈m/p⌉ reste sous m, une case n'a aucun
facteur premier <= n ; plus petite que (n + 1)², elle est première (théorème A).
Le programme dit pour quels n ce décompte suffit à démontrer la conjecture F.

Usage : python3 tiroirs.py [nmax]     (par défaut nmax = 200)
"""
import math
import sys


def premiers_jusqua(m):
    s = bytearray([1]) * (m + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, int(m ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, m + 1, i)))
    return [i for i in range(m + 1) if s[i]]


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    P = premiers_jusqua(nmax)
    certifiees, detail = [], []
    for n in range(2, nmax + 1):
        lo, hi = n * n, (n + 1) ** 2
        ok = True
        ligne = []
        for r, nom in ((1, '+'), (5, '-')):
            m = sum(1 for x in range(lo + 1, hi) if x % 6 == r)
            gardiens = [p for p in P if 5 <= p <= n]
            rayees = sum(math.ceil(m / p) for p in gardiens)
            ok &= rayees < m
            ligne.append((nom, m, len(gardiens), rayees))
        if ok:
            certifiees.append(n)
        detail.append((n, ok, ligne))
    print("tranches où les tiroirs forcent un premier sur chaque rayon :", certifiees)
    dernier = max(certifiees) if certifiees else 1
    trous = [n for n, ok, _ in detail if not ok and n < dernier]
    print("le certificat échoue en n =", ", ".join(map(str, trous)) + (
          f", puis pour tout n de {dernier + 1} à {nmax}" if dernier < nmax else ""))
    print("\n  n  rayon  cases m  gardiens  cases rayées au plus  certificat")
    for n, ok, ligne in detail[:25]:
        for nom, m, g, rayees in ligne:
            print(f"{n:3d}    {nom}    {m:5d}    {g:5d}    {rayees:10d}            {'oui' if rayees < m else 'non'}")


if __name__ == '__main__':
    main()

"""
oppermann.py
Les cribles MS, partie 4, encart III : l'escalier fin.
Mohamed Sy, décembre 2026. Licence MIT.

Version d'Oppermann de la conjecture F (point b de l'encart) : un premier sur
chaque rayon dans chaque moitié de tranche, ]n², n² + n[ et ]n² + n, (n + 1)²[.
Le programme liste les n <= nmax où une moitié de tranche laisse un rayon vide.

Usage : python3 oppermann.py [nmax]     (par défaut nmax = 20000)
Demande numpy.
"""
import sys

import numpy as np


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    s = np.ones(nmax + 2, bool)
    s[:2] = False
    for i in range(2, int((nmax + 1) ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    base = [int(p) for p in np.nonzero(s)[0]]
    echecs = []
    bloc = 500
    for a in range(2, nmax + 1, bloc):
        b = min(a + bloc, nmax + 1)            # tranches a <= n < b
        lo, hi = a * a, b * b
        seg = np.ones(hi - lo, bool)
        for p in base:
            if p * p >= hi:
                break
            debut = max(p * p, (lo + p - 1) // p * p)
            seg[debut - lo::p] = False
        x = lo + np.nonzero(seg)[0]
        for n in range(a, b):
            for nom, g, d in (('basse', n * n, n * n + n), ('haute', n * n + n, (n + 1) ** 2)):
                i0, i1 = np.searchsorted(x, g, 'right'), np.searchsorted(x, d, 'left')
                m6 = x[i0:i1] % 6
                for r, rayon in ((1, '+'), (5, '-')):
                    if not np.any(m6 == r):
                        echecs.append((n, nom, rayon))
    print(f"moitiés de tranche où un rayon est vide, 2 <= n <= {nmax} : {len(echecs)}")
    for n, nom, rayon in echecs:
        print(f"   n = {n:3d} : moitié {nom}, rayon {rayon}")
    tranches = sorted({n for n, _, _ in echecs})
    print(f"{len(tranches)} tranches en échec : {tranches}")


if __name__ == '__main__':
    main()

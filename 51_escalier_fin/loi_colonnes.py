"""
loi_colonnes.py
Les cribles MS, partie 4, encart III : l'escalier fin.
Mohamed Sy, décembre 2026. Licence MIT.

Loi H de l'encart : dans la tranche ]n², (n + 1)²[, une colonne du crible MS-N
est vide avec une probabilité voisine de exp(-g λ(n)), où
    λ(n) = (2n + 1) / (φ(N) ln(n² + n))
est le nombre de premiers attendu dans la colonne, et g ≈ 1,2 (exposant mesuré
par colonnes.py). Le programme en tire, pour chaque crible :
  - le nombre attendu de tranches en échec (n >= 2) : somme de 1 - (1 - exp(-g λ))^φ ;
  - le dernier échec prévu : le n à partir duquel l'espérance du nombre de
    colonnes vides restantes, somme de φ exp(-g λ(m)) pour m >= n, passe sous 1/2 ;
  - la forme fermée de l'encart : n0 ≈ (φ/g) · ln n0 · ln((2/g) · φ² · ln n0).
    Elle vient de la même condition : la somme vaut environ φ² ln n · exp(-g λ(n)) / g
    et λ(n) ≈ n / (φ ln n). Pour g = 1,2, 2/g = 1,67, que l'encart arrondit à 1,7.

Usage : python3 loi_colonnes.py [resultats/colonnes.json] [g]
        (avec le fichier de colonnes.py, les mesures s'affichent à côté de la loi)
Demande numpy.
"""
import json
import math
import sys
from math import gcd

import numpy as np

CRIBLES = (6, 30, 210, 2310, 30030, 510510)


def phi(N):
    return sum(1 for a in range(1, N) if gcd(a, N) == 1)


def lam(n, f):
    return (2 * n + 1) / (f * np.log(n * n + n))


def borne_haute(f, g):
    """Un n au-delà duquel φ exp(-g λ) est négligeable (< 1e-15)."""
    cible = math.log(f * 1e15) / g
    n = 10.0
    for _ in range(100):
        n = cible * f * math.log(n * n + n) / 2
    return int(n) + 1


def loi(N, g, bloc=1_000_000):
    f = phi(N)
    hm = borne_haute(f, g)
    total, sommes, debuts = 0.0, [], []
    for a in range(2, hm, bloc):
        n = np.arange(a, min(a + bloc, hm), dtype=np.float64)
        p0 = np.exp(-g * lam(n, f))
        total += float(np.sum(-np.expm1(f * np.log1p(-p0))))   # 1 - (1 - p0)^φ
        sommes.append(float(np.sum(f * p0)))
        debuts.append(a)
    # dernier échec prévu : plus petit n avec somme_{m >= n} φ p0(m) < 1/2
    reste = sum(sommes)
    dernier = 2
    for a, s in zip(debuts, sommes):
        if reste - s >= 0.5:
            reste -= s
            continue
        n = np.arange(a, min(a + bloc, hm), dtype=np.float64)
        queue = reste - np.concatenate(([0.0], np.cumsum(f * np.exp(-g * lam(n, f)))[:-1]))
        dernier = int(n[np.argmax(queue < 0.5)])
        break
    x = 10.0
    for _ in range(200):
        x = (f / g) * math.log(x) * math.log((2 / g) * f * f * math.log(x))
    return f, total, dernier, x


def echecs_attendus(N, g, a, b):
    """Nombre attendu de tranches en échec pour a <= n < b."""
    f = phi(N)
    n = np.arange(a, b, dtype=np.float64)
    p0 = np.exp(-g * lam(n, f))
    return float(np.sum(-np.expm1(f * np.log1p(-p0))))


def main():
    mesures, g = {}, 1.2
    for arg in sys.argv[1:]:
        if arg.endswith('.json'):
            with open(arg, encoding='utf-8') as fj:
                mesures = json.load(fj).get('bilan', {})
        else:
            g = float(arg)
    print(f"Loi des colonnes vides, g = {g}")
    print(f"{'crible':>9s} {'φ(N)':>6s} | {'tranches en échec':>17s} {'mesure':>7s} | "
          f"{'dernier échec':>13s} {'forme fermée':>12s} {'mesure':>8s}")
    lignes = []
    for N in CRIBLES:
        f, total, dernier, ferme = loi(N, g)
        m = mesures.get(str(N), {})
        m_tot = m.get('tranches_en_echec')
        m_der = m.get('dernier_echec')
        if m.get('echecs_jusqu_a_la_fin'):
            m_der = f"> {m_der}"
        elif m_tot == 0:
            m_der = 'aucun'

        lignes.append({'crible': N, 'phi': f, 'tranches_en_echec': round(total, 1), 'dernier_echec': dernier,
                       'forme_fermee': round(ferme), 'mesure_tranches': m_tot, 'mesure_dernier': m_der})
        print(f"{'MS-' + str(N):>9s} {f:6d} | {total:17.1f} {str(m_tot if m_tot is not None else '-'):>7s} | "
              f"{dernier:13d} {ferme:12.0f} {str(m_der if m_der is not None else '-'):>8s}")
    print("\nMS-6 : tranches en échec attendues "
          f"{echecs_attendus(6, g, 2, 17):.2f} pour 2 <= n <= 16, "
          f"{echecs_attendus(6, g, 17, 10 ** 6):.2f} pour n >= 17, "
          f"{echecs_attendus(6, g, 100, 10 ** 6):.1e} pour n >= 100 ; mesuré : aucune")


if __name__ == '__main__':
    main()

# mt_selberg.py — poids de Maynard–Tao contre poids de Selberg de dimension 2 (4.C.155).
# Masse principale d'un poids w(t) = (Σ_{d₁|t, d₂|t+g} λ_{d₁,d₂})², t parcourant une classe où t(t+g) est premier à 6g :
#     Q(λ) = Σ λ_d λ_e · 1[([d₁,e₁], [d₂,e₂]) = 1] / ([d₁,e₁]·[d₂,e₂])
# (densité exacte de {t : [d₁,e₁] | t, [d₂,e₂] | t + g} pour des modules premiers à 6g).
# La contrainte « w(p) ≥ 1 sur toute paire (p, p + g) de premiers > R » impose λ_{1,1} = ±1 : seul (1, 1) divise.
# On minimise Q sous λ_{1,1} = 1 :
#   (a) poids de Selberg de dimension 2 : λ_{d₁,d₂} = λ(d₁d₂) (dépend du produit) ;
#   (b) poids de Maynard–Tao : λ_{d₁,d₂} quelconques, support d₁d₂ ≤ R ;
#   (c) trois coordonnées (t, t + g, t + h) : w ≥ 1 exigé sur toute paire (t, t+g) premiers, quel que soit t + h.
# Résultat attendu : (a) = (b) exactement (le minimiseur de (b) ne dépend que du produit), et (c) ≥ (a).
import itertools, math, sys
import numpy as np
from fractions import Fraction as Fr

def premiers(n):
    s = [True] * (n + 1); s[0] = s[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            for j in range(i * i, n + 1, i): s[j] = False
    return [i for i in range(n + 1) if s[i]]

def sqf_list(R, P):
    out = [1]
    for p in P:
        out += [d * p for d in out if d * p <= R]
    return sorted(out)

def selberg_G(R, P):
    """G₂(R) = Σ_{d ≤ R} μ²(d) Π_{p|d} 2/(p − 2) (exact, Fraction)."""
    tot = Fr(0)
    for d in sqf_list(R, P):
        v = Fr(1)
        for p in P:
            if d % p == 0: v *= Fr(2, p - 2)
        tot += v
    return tot

def masse_min(vars_, dens):
    """min λᵀQλ sous λ_0 = 1 (λ_0 = première variable) ; Q[i][j] = dens(v_i, v_j)."""
    n = len(vars_)
    Q = np.array([[dens(vars_[i], vars_[j]) for j in range(n)] for i in range(n)], dtype=float)
    # λ = (1, x) : min 1 + 2 bᵀx + xᵀ A x  →  x = −A⁻¹ b, valeur 1 − bᵀA⁻¹b
    A = Q[1:, 1:]; b = Q[0, 1:]
    x = np.linalg.solve(A, -b)
    return 1 + b @ x, np.concatenate([[1.0], x])

def run(R, g=2):
    P = [p for p in premiers(R) if p >= 5 and g % p != 0]
    # (a) Selberg : variables λ(d), d ≤ R ; Q_S(d, e) = Π_{p | [d,e]} 2/p
    D = sqf_list(R, P)
    def densS(d, e):
        l = d * e // math.gcd(d, e); v = 1.0
        for p in P:
            if l % p == 0: v *= 2.0 / p
        return v
    mS, _ = masse_min(D, densS)
    G = selberg_G(R, P)
    # (b) Maynard–Tao : variables (d₁, d₂), d₁d₂ ≤ R, premiers entre eux
    V2 = [(d1, d2) for d1 in D for d2 in D if d1 * d2 <= R and math.gcd(d1, d2) == 1]
    V2.sort(key=lambda v: (v[0] * v[1], v))
    def dens2(u, v):
        a = u[0] * v[0] // math.gcd(u[0], v[0]); b = u[1] * v[1] // math.gcd(u[1], v[1])
        return 0.0 if math.gcd(a, b) > 1 else 1.0 / (a * b)
    mM, lam = masse_min(V2, dens2)
    # le minimiseur de (b) dépend-il seulement du produit ?
    byprod = {}
    for v, l in zip(V2, lam): byprod.setdefault(v[0] * v[1], []).append(l)
    spread = max((max(ls) - min(ls)) for ls in byprod.values())
    return dict(R=R, nS=len(D), nM=len(V2), selberg=mS, inv_G=float(1 / G), maynard=mM, ecart=mM - mS, dispersion=spread)

def run3(R, g=2, h=4):
    """(c) trois coordonnées. Contrainte : pour chaque motif de divisibilité de t + h par les petits premiers
    (classe de t modulo M = Π p ≤ R), le coefficient effectif de (1, 1) vaut ±1. On minimise la masse totale en
    choisissant, classe par classe, le meilleur poids de dimension 2 de niveau R/d₃ — borne inférieure exacte de (c)."""
    P = [p for p in premiers(R) if p >= 5 and g % p != 0 and h % p != 0 and (h - g) % p != 0]
    # dans une classe où d₃ | t + h (d₃ produit de premiers de P), les (d₁, d₂) admissibles vérifient d₁d₂d₃' ≤ R pour
    # les d₃' | d₃ utilisés : le meilleur cas est d₃' = 1, niveau R ; d'où masse ≥ masse de Selberg au niveau R,
    # avec égalité quand λ ne dépend pas de la troisième coordonnée.
    return None

if __name__ == '__main__':
    print('R    variables (Selberg / MT)   masse Selberg   1/G₂(R)        masse MT       écart MT − Selberg   dispersion du minimiseur MT')
    for R in [5, 7, 11, 13, 35, 77, 143, 300, 600, 1000]:
        r = run(R)
        print(f"{r['R']:<5d}{r['nS']:>6d} / {r['nM']:<10d}{r['selberg']:>16.12f}{r['inv_G']:>16.12f}{r['maynard']:>16.12f}"
              f"{r['ecart']:>18.2e}{r['dispersion']:>18.2e}", flush=True)

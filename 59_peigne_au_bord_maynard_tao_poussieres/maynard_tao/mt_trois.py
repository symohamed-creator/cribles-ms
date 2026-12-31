# mt_trois.py — trois coordonnées (t, t + g, t + h) : peut-on battre Selberg de dimension 2 ? (4.C.155)
# Contrainte : w(t) ≥ 1 pour toute paire (t, t + g) de premiers > R, quel que soit t + h.
# (i) signe fixe : Σ_{d₃ | m} λ_{1,1,d₃} = 1 pour tout m  ⟺  λ_{1,1,1} = 1, λ_{1,1,d₃} = 0 (d₃ > 1) : problème convexe ;
# (ii) signe alterné : Σ_{d₃ | m} λ_{1,1,d₃} = (−1)^ω(m)  ⟺  λ_{1,1,d₃} = (−2)^ω(d₃).
# Les autres λ_{d₁,d₂,d₃} (d₁d₂ > 1) sont libres, support d₁d₂d₃ ≤ R.
import math, numpy as np, sys
sys.path.insert(0, '.')
from mt_selberg import premiers, sqf_list, run as run2

def run3(R, g=2, h=6, mode='fixe'):
    P = [p for p in premiers(R) if p >= 5 and all(x % p for x in (g, h, h - g))]
    D = sqf_list(R, P)
    V = [(a, b, c) for a in D for b in D for c in D
         if a * b * c <= R and math.gcd(a, b) == 1 and math.gcd(a, c) == 1 and math.gcd(b, c) == 1]
    fixed = {}
    for v in V:
        if v[0] == 1 and v[1] == 1:
            fixed[v] = (1.0 if v[2] == 1 else 0.0) if mode == 'fixe' else float((-2) ** sum(1 for p in P if v[2] % p == 0))
    free = [v for v in V if v not in fixed]
    def dens(u, v):
        l = [u[i] * v[i] // math.gcd(u[i], v[i]) for i in range(3)]
        if math.gcd(l[0], l[1]) > 1 or math.gcd(l[0], l[2]) > 1 or math.gcd(l[1], l[2]) > 1: return 0.0
        return 1.0 / (l[0] * l[1] * l[2])
    Fv = list(fixed); lf = np.array([fixed[v] for v in Fv])
    Qff = np.array([[dens(a, b) for b in Fv] for a in Fv])
    Qxf = np.array([[dens(a, b) for b in Fv] for a in free])
    Qxx = np.array([[dens(a, b) for b in free] for a in free])
    # min_x  lfᵀQff lf + 2 xᵀ Qxf lf + xᵀ Qxx x
    rhs = Qxf @ lf
    x = np.linalg.solve(Qxx, -rhs)
    val = lf @ Qff @ lf + 2 * x @ rhs + x @ Qxx @ x
    return val, len(V)

if __name__ == '__main__':
    print('R     Selberg dim 2      trois coordonnées (signe fixe)   (signe alterné)   nb variables')
    for R in [35, 77, 143, 300, 600]:
        s2 = run2(R)['selberg']
        v1, n1 = run3(R, mode='fixe')
        v2, _ = run3(R, mode='alterne')
        print(f'{R:<6d}{s2:>16.12f}{v1:>26.12f}{v2:>22.6f}{n1:>12d}', flush=True)

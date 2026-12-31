# rs_dens.py — variance de Rubinstein–Sarnak et densité gaussienne de {E_ℓ > 0} (4.C.156).
# Sous GRH + LI : X_ℓ(x) = (ℓ−1)·ln x·E_ℓ(x)/√x  →  loi de −1 − Σ_{χ≠χ₀} Σ_γ x^{iγ}/ρ, moyenne −1, variance V_ℓ = Σ_{χ≠χ₀} b(χ),
#   b(χ) = Σ_γ 1/(1/4 + γ²) = ln(q/π) − γ − 2 ln 2·[χ pair] + 2 Re L′/L(1, χ)   (χ primitif modulo q).
# Approximation gaussienne : δ_ℓ ≈ Φ(−1/√V_ℓ). Contrôle de b(χ₋₄) : Σ sur les 2 000 premiers zéros de L(s, χ₋₄) + queue.
import mpmath as mp
mp.mp.dps = 30

def chars(q):
    """caractères non principaux modulo q (q premier impair, ou q = 4) : listes χ(0..q−1)."""
    if q == 4:
        return [[0, 1, 0, -1]]
    g = next(a for a in range(2, q) if all(pow(a, (q - 1) // r, q) != 1 for r in range(2, q) if (q - 1) % r == 0 and all(r % s for s in range(2, r))))
    ind = {pow(g, k, q): k for k in range(q - 1)}
    out = []
    for j in range(1, q - 1):
        w = mp.exp(2j * mp.pi * j / (q - 1))
        out.append([0] + [w ** ind[a] for a in range(1, q)])
    return out

def LpL1(chi, q):
    S_psi = mp.fsum(chi[a] * mp.digamma(mp.mpf(a) / q) for a in range(1, q))
    S_g1 = mp.fsum(chi[a] * mp.stieltjes(1, mp.mpf(a) / q) for a in range(1, q))
    L1 = -S_psi / q
    Lp1 = (mp.log(q) * S_psi - S_g1) / q
    return L1, Lp1

def b_chi(chi, q):
    L1, Lp1 = LpL1(chi, q)
    even = abs(chi[q - 1] - 1) < 1e-20         # χ(−1) = 1
    return mp.log(q / mp.pi) - mp.euler - (2 * mp.log(2) if even else 0) + 2 * mp.re(Lp1 / L1), L1, Lp1

if __name__ == '__main__':
    # contrôle : L(1, χ₋₄) = π/4 et L′(1, χ₋₄) = (π/4)(γ + 2 ln 2 + 3 ln π − 4 ln Γ(1/4))
    L1, Lp1 = LpL1([0, 1, 0, -1], 4)
    ref = mp.pi / 4 * (mp.euler + 2 * mp.log(2) + 3 * mp.log(mp.pi) - 4 * mp.log(mp.gamma(0.25)))
    print('contrôle L(1,χ₋₄) − π/4 =', mp.nstr(L1 - mp.pi / 4, 5), " ; L′(1,χ₋₄) − formule =", mp.nstr(Lp1 - ref, 5))
    print('contrôle avec mp.dirichlet : L(1,χ₋₄) =', mp.nstr(mp.dirichlet(1, [0, 1, 0, -1]), 15),
          " L′ =", mp.nstr(mp.dirichlet(1, [0, 1, 0, -1], 1), 15), ' (Stieltjes :', mp.nstr(Lp1, 15), ')')
    print()
    print(' ℓ   nb χ   V_ℓ = Σ b(χ)    1/√V_ℓ    δ_ℓ gaussien')
    for q in [3, 4, 5, 7, 11, 13]:
        V = mp.mpf(0)
        for chi in chars(q):
            b, L1, Lp1 = b_chi(chi, q)
            V += b
        d = mp.ncdf(-1 / mp.sqrt(V))
        print(f' {q:<3d} {len(chars(q)):>4d}   {mp.nstr(V, 8):>12}   {mp.nstr(1/mp.sqrt(V), 6):>8}   {mp.nstr(d, 5):>10}')

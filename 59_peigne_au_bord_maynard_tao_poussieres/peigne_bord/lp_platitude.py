# -*- coding: utf-8 -*-
"""
lp_platitude.py — « propagation de platitude » (4.C.119.5).

Question. On connaît le facteur de forme F de Montgomery sur [−A, A] :
F = δ₀ + min(|α|, 1). On sait seulement, au-delà, que F ≥ 0 et que sa
transformée de Fourier P = δ₀ + ρ a ρ ≥ 0 (mesure de paires positive).
Quelle masse m*(A, α₀) un atome de F peut-il porter en ±α₀ ?

Majorant (dual, valable sur tout ℝ). Pour H paire, continue, à support
compact, avec Ĥ ≤ 0 partout, H ≥ 0 pour |α| > A et H(α₀) = 1/2 :
    m ≤ Ĥ(0) − H(0) − ∫_{−A}^{A} H(α) min(|α|, 1) dα.
H est une combinaison de fonctions chapeaux de pas Δ = 1/n sur [−L, L] :
Ĥ(u) = Δ sinc²(Δu) T(2πΔu), T(θ) = h₀ + 2 Σ h_j cos jθ, et Ĥ ≤ 0 ⟺ T ≤ 0
sur [0, π]. Contrainte semi-infinie traitée par plans coupants, puis
vérifiée sur une grille FFT de 2^22 points avec la borne (Δθ)²/8·max|T″| ;
l'excès éventuel est retiré de h₀ (ce qui garde toutes les contraintes).

Minorant (primal exact). Mesures F de période L_p, avec atomes et densité
continue affine par morceaux sur la grille ΔZ. Alors
    c_k = A_k/L_p − (L_p/(4π²k²)) S_k,
où A_k (atomes) et S_k (sauts de pente) sont N-périodiques en k
(N = L_p/Δ). Les conditions c_k ≥ 0 pour 1 ≤ k ≤ N et A_r ≥ 0 pour tout r
suffisent pour tous les k ≥ 1 (dans chaque classe r mod N, c_k est
monotone en k). Programme linéaire fini, sans troncature ; la solution
est revérifiée en précision 40 chiffres (mpmath).
"""
import sys, time, math
import numpy as np
from scipy.optimize import linprog

TWO_PI = 2.0 * math.pi


# ---------------------------------------------------------------- dual --
def coeffs_int(n, jA, M):
    """c_j = ∫_0^A Λ_j(α) min(α,1) dα (Simpson, exact sur chaque maille)."""
    D = 1.0 / n
    c = np.zeros(M + 1)
    k = np.arange(jA)
    a = k * D
    m = (k + 0.5) * D
    b = (k + 1) * D
    fa, fm, fb = np.minimum(a, 1.0), np.minimum(m, 1.0), np.minimum(b, 1.0)
    np.add.at(c, k, D / 6.0 * (fa + 2.0 * fm))
    np.add.at(c, k + 1, D / 6.0 * (2.0 * fm + fb))
    return c


def T_on_grid(h, nfft):
    """T(θ_k), θ_k = 2πk/nfft, k = 0..nfft/2."""
    cc = np.zeros(nfft)
    cc[0] = h[0]
    cc[1:len(h)] = 2.0 * h[1:]
    return np.fft.rfft(cc).real


def dual_bound(A, a0, n, L, nfft=1 << 22, maxit=60, verbose=False):
    D = 1.0 / n
    M = int(round(L * n))
    jA = int(round(A * n))
    j0 = int(round(a0 * n))
    assert abs(jA - A * n) < 1e-9 and abs(j0 - a0 * n) < 1e-9 and j0 < M
    nv = M  # h_0 .. h_{M-1} ; h_M = 0
    cint = coeffs_int(n, jA, M)[:nv]
    obj = np.full(nv, 2.0 * D)
    obj[0] = D - 1.0
    obj -= 2.0 * cint
    bounds = []
    for j in range(nv):
        if j == j0:
            bounds.append((0.5, 0.5))
        elif j >= jA:
            bounds.append((0.0, None))
        else:
            bounds.append((None, None))
    jj = np.arange(nv)
    th = list(np.linspace(0.0, math.pi, 2 * nv + 1))
    t0 = time.time()
    for it in range(maxit):
        TH = np.array(th)
        Aub = 2.0 * np.cos(np.outer(TH, jj))
        Aub[:, 0] = 1.0
        bub = np.zeros(len(TH))
        res = linprog(obj, A_ub=Aub, b_ub=bub, bounds=bounds, method="highs",
                      options={"primal_feasibility_tolerance": 1e-10,
                               "dual_feasibility_tolerance": 1e-10})
        if res.status != 0:
            raise RuntimeError(res.message)
        h = res.x
        Tg = T_on_grid(h, nfft)
        # maxima locaux positifs
        pos = np.where(Tg > 1e-8)[0]
        if verbose:
            print(f"   it {it}: LP {res.fun:.6f}, maxT {Tg.max():.2e}, viol {len(pos)}, "
                  f"{len(th)} θ, {time.time()-t0:.0f} s", flush=True)
        if len(pos) == 0:
            break
        # ajoute les maxima locaux des zones violées
        loc = pos[(np.r_[Tg[pos] >= Tg[np.maximum(pos - 1, 0)]]) &
                  (np.r_[Tg[pos] >= Tg[np.minimum(pos + 1, len(Tg) - 1)]])]
        if len(loc) == 0:
            loc = pos[:1]
        th.extend(list(TWO_PI * loc / nfft))
    # vérification rigoureuse et correction de h_0
    Tg = T_on_grid(h, nfft)
    dth = TWO_PI / nfft
    Tpp = 2.0 * np.sum(jj.astype(float) ** 2 * np.abs(h))
    excess = Tg.max() + dth * dth / 8.0 * Tpp + 1e-9 * (1.0 + np.abs(h).sum()) * 1e-3
    hh = h.copy()
    if excess > 0:
        hh[0] -= excess
    val = float(obj @ hh)
    return val, hh, excess


# -------------------------------------------------------------- primal --
def primal_bound(A, a0, n, Lp, eta=1e-8, verbose=False, return_sol=False):
    D = 1.0 / n
    N = int(round(Lp * n))
    assert N % 2 == 0
    H = N // 2
    jA = int(round(A * n))
    j0 = int(round(a0 * n))
    assert abs(jA - A * n) < 1e-9 and abs(j0 - a0 * n) < 1e-9 and jA < j0 <= H
    # variables : f_i (i = jA+1..H), a_i (i = jA+1..H)
    idx = np.arange(jA + 1, H + 1)
    nfv = len(idx)
    nv = 2 * nfv
    # densité connue
    fk = np.minimum(np.arange(0, H + 2) * D, 1.0)  # f_0..f_{H+1} (seuls ≤ jA comptent)
    # f complet = fknown (i ≤ jA) + Ef @ x (i > jA) ; sauts s_i = (f_{i+1} − 2f_i + f_{i−1})/Δ
    # on construit, pour i = 0..H, s_i = s0_i + Sx[i] @ x
    s0 = np.zeros(H + 1)
    Sx = np.zeros((H + 1, nv))

    def fval(i):
        """(constante, vecteur) pour f_i avec symétrie f_{-i}=f_i et f_{H+j}=f_{H-j}."""
        if i < 0:
            i = -i
        if i > H:
            i = 2 * H - i
        vec = np.zeros(nv)
        if i <= jA:
            return fk[i], vec
        vec[i - (jA + 1)] = 1.0
        return 0.0, vec

    for i in range(H + 1):
        cm, vm = fval(i - 1)
        c0, v0 = fval(i)
        cp, vp = fval(i + 1)
        s0[i] = (cp - 2 * c0 + cm) / D
        Sx[i] = (vp - 2 * v0 + vm) / D
    # poids de symétrie (période entière : i = 0 et i = H une fois, les autres deux fois)
    wsym = np.full(H + 1, 2.0)
    wsym[0] = 1.0
    wsym[H] = 1.0
    ks = np.arange(1, N + 1)
    C = np.cos(TWO_PI * np.outer(ks, np.arange(H + 1)) / N)  # N × (H+1)
    Sk_const = C @ (wsym * s0)
    Sk_x = C @ (wsym[:, None] * Sx)
    # atomes : 1 en 0 (fixe), a_i en ±iΔ (i > jA), a_H une fois
    watom = np.full(nfv, 2.0)
    if idx[-1] == H:
        watom[-1] = 1.0
    Ak_const = np.ones(N)
    Ak_x = np.zeros((N, nv))
    Ak_x[:, nfv:] = C[:, idx] * watom[None, :]
    fac = (Lp / (4.0 * math.pi ** 2)) / ks.astype(float) ** 2
    ck_const = Ak_const / Lp - fac * Sk_const
    ck_x = Ak_x / Lp - fac[:, None] * Sk_x
    # contraintes ≥ : c_k ≥ eta (k = 1..N) ; A_r ≥ 0 (r = 1..H ; r = N ≡ 0 inclus via k = N)
    rows_c = -ck_x
    rhs_c = ck_const - eta
    rows_A = -Ak_x[:H]          # r = 1..H
    rhs_A = Ak_const[:H]
    rows_A0 = -Ak_x[N - 1:N]    # r = 0 (k = N)
    rhs_A0 = Ak_const[N - 1:N]
    # c_0 ≥ 1 : (1/Lp)[1 + Σ watom a + Δ(f_0 + 2Σ f_i + f_H)] ≥ 1
    wf = np.full(H + 1, 2.0)
    wf[0] = 1.0
    wf[H] = 1.0
    c0_const = (1.0 + D * np.sum(wf[:jA + 1] * fk[:jA + 1])) / Lp
    c0_x = np.zeros(nv)
    c0_x[:nfv] = D * wf[idx] / Lp
    c0_x[nfv:] = watom / Lp
    A_ub = np.vstack([rows_c, rows_A, rows_A0, -c0_x[None, :]])
    b_ub = np.concatenate([rhs_c, rhs_A, rhs_A0, [c0_const - 1.0 - 1e-9]])
    obj = np.zeros(nv)
    obj[nfv + (j0 - (jA + 1))] = -1.0
    res = linprog(obj, A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * nv, method="highs",
                  options={"primal_feasibility_tolerance": 1e-10,
                           "dual_feasibility_tolerance": 1e-10})
    if res.status != 0:
        raise RuntimeError(res.message)
    x = np.maximum(res.x, 0.0)
    m = x[nfv + (j0 - (jA + 1))]
    # vérification float64
    ck = ck_const + ck_x @ x
    Ar = Ak_const + Ak_x @ x
    c0 = c0_const + c0_x @ x
    # mélange avec F_sûr = peigne accordé de période L_p (atome 1 en 0, densité min(|α|, 1)) :
    # mêmes valeurs sur [−A, A], A_r = 1, c_k ≥ 0, c_0 = 1 ; il efface les A_r ≈ −1e−13 dus au solveur.
    lam = 1e-8
    xs = np.zeros(nv); xs[:nfv] = 1.0
    ck_s = ck_const + ck_x @ xs
    Ar_s = Ak_const + Ak_x @ xs
    c0_s = c0_const + c0_x @ xs
    ck2 = (1 - lam) * ck + lam * ck_s
    Ar2 = (1 - lam) * Ar + lam * Ar_s
    c02 = (1 - lam) * c0 + lam * c0_s
    m = (1 - lam) * m
    ok = (ck2.min() > 1e-10) and (Ar2.min() > 1e-10) and (c02 >= 1.0) and (ck_s.min() >= 0) and (abs(c0_s - 1) < 1e-12)
    info = dict(minck=ck2.min(), minA=Ar2.min(), c0=c02, ok=ok)
    if return_sol:
        return m, x, info, (idx, nfv, jA, H, N, D, Lp)
    return m, info


def verify_primal_mp(x, meta, digits=40):
    """Revérifie c_k ≥ 0 (1 ≤ k ≤ N), A_r ≥ 0, c_0 ≥ 1 en précision mpmath."""
    import mpmath as mp
    mp.mp.dps = digits
    idx, nfv, jA, H, N, D, Lp = meta
    n = int(round(1 / D))
    f = [mp.mpf(min(i, n)) / n for i in range(H + 1)]
    for t, i in enumerate(idx):
        f[i] = mp.mpf(x[t])
    a = {int(i): mp.mpf(x[nfv + t]) for t, i in enumerate(idx)}
    Dm = mp.mpf(1) / n
    Lpm = mp.mpf(Lp)

    def fv(i):
        if i < 0:
            i = -i
        if i > H:
            i = 2 * H - i
        return f[i]
    s = [(fv(i + 1) - 2 * fv(i) + fv(i - 1)) / Dm for i in range(H + 1)]
    minc = mp.inf
    minA = mp.inf
    two_pi = 2 * mp.pi
    for k in range(1, N + 1):
        ang = two_pi * k / N
        Sk = s[0] + s[H] * mp.cos(ang * H) + 2 * mp.fsum(s[i] * mp.cos(ang * i) for i in range(1, H))
        Ak = 1 + mp.fsum((1 if i == H else 2) * ai * mp.cos(ang * i) for i, ai in a.items())
        ck = Ak / Lpm - Lpm / (4 * mp.pi ** 2 * k * k) * Sk
        minc = min(minc, ck)
        minA = min(minA, Ak)
    tot = 1 + mp.fsum((1 if i == H else 2) * ai for i, ai in a.items()) \
        + Dm * (f[0] + f[H] + 2 * mp.fsum(f[1:H]))
    return float(minc), float(minA), float(tot / Lpm)


# ------------------------------------------------------- peigne accordé --
def comb_check(a0, A):
    """Peigne de période α₀ (proposition 75.4 avec c = 1/α₀) : F = 1 sur [1, α₀ − 1]."""
    return 1.0 if A <= a0 - 1 + 1e-12 else None


if __name__ == "__main__":
    print(__doc__)
    t0 = time.time()
    from fractions import Fraction as Fr

    def run(a0, A, n, Lps, L):
        best = -1.0
        for Lp in Lps:
            m, info = primal_bound(float(A), float(a0), n, Lp)
            assert info["ok"]
            best = max(best, m)
        v, _, e = dual_bound(float(A), float(a0), n, L)
        print(f"  {str(A):>7}  {float(A):.4f}  n={n:<3d} L_p={'/'.join(map(str, Lps)):<6s} L={L:<3d}  {best:.5f}   {v:.5f}"
              f"   écart {v - best:.4f}   ({time.time()-t0:.0f} s)", flush=True)
        return best, v

    print("Peigne accordé (proposition 75.4, c = 1/α₀) : F = 1 sur [1, α₀ − 1], donc m*(A, α₀) = 1 pour tout A ≤ α₀ − 1.")
    print("Toutes les solutions primales sont certifiées (c_k ≥ 0 pour tout k, A_r ≥ 0, c_0 ≥ 1, marges 1e-8).")
    print()
    print("== α₀ = 2 : minorant (primal périodique certifié) et majorant (dual sur ℝ) de m*(A, 2) ==")
    print("        A      A      grille / périodes          minorant   majorant")
    for A, n in [(Fr(1), 20), (Fr(8, 7), 21), (Fr(5, 4), 20), (Fr(4, 3), 21), (Fr(3, 2), 20), (Fr(5, 3), 21),
                 (Fr(7, 4), 20), (Fr(19, 10), 20), (Fr(39, 20), 20)]:
        run(2, A, n, [32], 16)
    print("  raffinements à A = 3/2 :")
    m, info = primal_bound(1.5, 2.0, 20, 48)
    print(f"    primal n = 20, L_p = 48 : {m:.5f} {'✓' if info['ok'] else '✗'}   ({time.time()-t0:.0f} s)", flush=True)
    v, _, e = dual_bound(1.5, 2.0, 40, 16)
    print(f"    dual   n = 40, L = 16  : {v:.5f}   ({time.time()-t0:.0f} s)", flush=True)
    print("  A = 199/100 (grille 1/100) :")
    run(2, Fr(199, 100), 100, [8], 8)
    print()
    print("== α₀ = 9/4 (périodes 32 et 36 = 16·α₀ ; on garde le meilleur minorant) ==")
    for A in [Fr(5, 4), Fr(3, 2), Fr(7, 4), Fr(2), Fr(11, 5)]:
        run(Fr(9, 4), A, 20, [32, 36], 16)
    print()
    print("== α₀ = 5/2 (périodes 30 = 12·α₀ et 32) ==")
    for A in [Fr(3, 2), Fr(2), Fr(9, 4), Fr(49, 20)]:
        run(Fr(5, 2), A, 20, [30, 32], 16)
    print(f"temps total {time.time()-t0:.0f} s")

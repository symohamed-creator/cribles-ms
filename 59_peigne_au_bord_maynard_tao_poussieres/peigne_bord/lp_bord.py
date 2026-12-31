# -*- coding: utf-8 -*-
"""
lp_bord.py — le peigne caché quand l'atome est au bord de la zone connue (4.C.154).

Question de lp_platitude.py (4.C.119.5), avec F connu sur l'intervalle OUVERT ]−A, A[ :
F = δ₀ + min(|α|, 1) sur ]−A, A[ ; au-delà, F ≥ 0 ; F̂ = δ₀ + ρ avec ρ ≥ 0.
m*(A, α₀) = masse maximale d'un atome de F en ±α₀ (α₀ ≥ A). Ici on autorise α₀ = A.

Minorant (primal). Mesure F de période L_p : atome 1 en 0, atomes a_i en ±iΔ pour i ≥ jA (le bord
compris), densité continue affine par morceaux, connue (= min(iΔ, 1)) aux nœuds i ≤ jA, libre au-delà.
Mêmes conditions suffisantes que lp_platitude : c_k ≥ η (1 ≤ k ≤ N), A_r ≥ η (toutes classes), c_0 ≥ 1.

Majorant (dual). Celui de lp_platitude, inchangé : h_j ≥ 0 pour j ≥ jA (H ≥ 0 sur |α| ≥ A, bord compris),
h_{j0} = 1/2. La dérivation n'utilise que H ≥ 0 sur le fermé |α| ≥ A, donc reste valable quand
l'atome est en α₀ = A.
"""
import os, sys, time, math, json
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp_platitude import dual_bound  # noqa: E402

TWO_PI = 2.0 * math.pi


def primal_bord(A, a0, n, Lp, eta=1e-8, return_sol=False):
    D = 1.0 / n
    N = int(round(Lp * n)); assert N % 2 == 0
    H = N // 2
    jA = int(round(A * n)); j0 = int(round(a0 * n))
    assert abs(jA - A * n) < 1e-9 and abs(j0 - a0 * n) < 1e-9 and jA <= j0 <= H
    idf = np.arange(jA + 1, H + 1)          # densités libres
    ida = np.arange(jA, H + 1)              # atomes libres (bord compris)
    nf, na = len(idf), len(ida)
    nv = nf + na
    fk = np.minimum(np.arange(0, H + 2) * D, 1.0)

    def fval(i):
        if i < 0: i = -i
        if i > H: i = 2 * H - i
        vec = np.zeros(nv)
        if i <= jA:
            return fk[i], vec
        vec[i - (jA + 1)] = 1.0
        return 0.0, vec

    s0 = np.zeros(H + 1); Sx = np.zeros((H + 1, nv))
    for i in range(H + 1):
        cm, vm = fval(i - 1); c0, v0 = fval(i); cp, vp = fval(i + 1)
        s0[i] = (cp - 2 * c0 + cm) / D
        Sx[i] = (vp - 2 * v0 + vm) / D
    wsym = np.full(H + 1, 2.0); wsym[0] = 1.0; wsym[H] = 1.0
    ks = np.arange(1, N + 1)
    C = np.cos(TWO_PI * np.outer(ks, np.arange(H + 1)) / N)
    Sk_const = C @ (wsym * s0)
    Sk_x = C @ (wsym[:, None] * Sx)
    watom = np.where(ida == H, 1.0, 2.0)
    Ak_const = np.ones(N)
    Ak_x = np.zeros((N, nv))
    Ak_x[:, nf:] = C[:, ida] * watom[None, :]
    fac = (Lp / (4.0 * math.pi ** 2)) / ks.astype(float) ** 2
    ck_const = Ak_const / Lp - fac * Sk_const
    ck_x = Ak_x / Lp - fac[:, None] * Sk_x
    wf = np.full(H + 1, 2.0); wf[0] = 1.0; wf[H] = 1.0
    c0_const = (1.0 + D * np.sum(wf[:jA + 1] * fk[:jA + 1])) / Lp
    c0_x = np.zeros(nv)
    c0_x[:nf] = D * wf[idf] / Lp
    c0_x[nf:] = watom / Lp
    A_ub = np.vstack([-ck_x, -Ak_x[:H], -Ak_x[N - 1:N], -c0_x[None, :]])
    b_ub = np.concatenate([ck_const - eta, Ak_const[:H] - eta, Ak_const[N - 1:N] - eta, [c0_const - 1.0 - 1e-9]])
    obj = np.zeros(nv); obj[nf + (j0 - jA)] = -1.0
    t0 = time.time()
    res = linprog(obj, A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * nv, method="highs",
                  options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10})
    if res.status != 0:
        raise RuntimeError(res.message)
    x = np.maximum(res.x, 0.0)
    m = x[nf + (j0 - jA)]
    ck = ck_const + ck_x @ x; Ar = Ak_const + Ak_x @ x; c0 = c0_const + c0_x @ x
    info = dict(minck=float(ck.min()), minA=float(Ar.min()), c0=float(c0), temps=time.time() - t0)
    if return_sol:
        return m, x, info, dict(idf=idf.tolist(), ida=ida.tolist(), jA=jA, j0=j0, H=H, N=N, n=n, Lp=Lp)
    return m, info


if __name__ == '__main__':
    mode = sys.argv[1]
    A = float(sys.argv[2]); n = int(sys.argv[3]); L = int(sys.argv[4])
    a0 = float(sys.argv[5]) if len(sys.argv) > 5 else 2.0
    tag = f'{mode}_A{A:g}_n{n}_L{L}'
    t0 = time.time()
    if mode == 'primal':
        m, x, info, meta = primal_bord(A, a0, n, L, return_sol=True)
        np.save(f'{tag}.npy', x)
        json.dump(dict(m=float(m), info=info, meta=meta), open(f'{tag}.json', 'w'))
        print(f'{tag}: m ≥ {m:.6f}  {info}  ({time.time() - t0:.0f} s)', flush=True)
    else:
        v, h, e = dual_bound(A, a0, n, L)
        np.save(f'{tag}.npy', h)
        json.dump(dict(v=float(v), excess=float(e)), open(f'{tag}.json', 'w'))
        print(f'{tag}: m ≤ {v:.6f}  excès {e:.2e}  ({time.time() - t0:.0f} s)', flush=True)

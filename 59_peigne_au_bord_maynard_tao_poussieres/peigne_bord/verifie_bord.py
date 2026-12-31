# verifie_bord.py — vérification autonome des certificats de m*(A, α₀), atome au bord compris (4.C.154).
# Lit seulement les fichiers JSON (aucun programme linéaire, aucune FFT) :
#   python3 verifie_bord.py certificat_primal.json certificat_dual.json
import sys, json
from fractions import Fraction as Fr
from mpmath import iv
iv.dps = 60

def verifie_primal(P):
    n, Lp, jA, j0 = P['n'], P['Lp'], P['jA'], P['j0']
    D = Fr(1, n); N = Lp * n; H = N // 2
    f = [min(Fr(i, n), Fr(1)) for i in range(H + 1)]
    for i, v in P['f'].items(): f[int(i)] = Fr(v)
    a = {int(i): Fr(v) for i, v in P['a'].items()}
    ida = sorted(a)
    assert min(ida) >= jA and all(v >= 0 for v in f) and all(v >= 0 for v in a.values())
    assert all(f[i] == min(Fr(i, n), Fr(1)) for i in range(jA + 1)), 'F doit valoir min(|α|, 1) sur ]−A, A['
    fv = lambda i: f[2 * H - abs(i)] if abs(i) > H else f[abs(i)]
    s = [(fv(i + 1) - 2 * fv(i) + fv(i - 1)) / D for i in range(H + 1)]
    ivq = lambda r: iv.mpf(r.numerator) / iv.mpf(r.denominator)
    pi = iv.pi
    cosm = [iv.cos(2 * pi * iv.mpf(m) / N) for m in range(N)]
    sv = [ivq((1 if i in (0, H) else 2) * s[i]) for i in range(H + 1)]
    av = {i: ivq((1 if i == H else 2) * a[i]) for i in ida}
    minA = minc = None
    for k in range(1, N + 1):
        Ak = iv.mpf(1) + sum((av[i] * cosm[(k * i) % N] for i in ida), iv.mpf(0))
        Sk = sum((sv[i] * cosm[(k * i) % N] for i in range(H + 1)), iv.mpf(0))
        ck = Ak / Lp - (iv.mpf(Lp) / (4 * pi ** 2 * k * k)) * Sk
        minA = Ak.a if minA is None or Ak.a < minA else minA
        minc = ck.a if minc is None or ck.a < minc else minc
    c0 = (1 + sum((1 if i == H else 2) * a[i] for i in ida) + D * (f[0] + f[H] + 2 * sum(f[1:H]))) / Lp
    ok = bool(minA > 0 and minc > 0 and c0 >= 1)
    return ok, a[j0], float(minA.a), float(minc.a)

def verifie_dual(Dl):
    n, jA, j0 = Dl['n'], Dl['jA'], Dl['j0']
    h = [Fr(v) for v in Dl['h']]; G = [int(v) for v in Dl['g']]; SC = int(Dl['g_scale']); eta = Fr(Dl['eta'])
    D = Fr(1, n); M = len(h)
    assert h[j0] == Fr(1, 2) and all(h[j] >= 0 for j in range(jA, M))
    p = [-h[0] - eta / 2] + [-v for v in h[1:]]
    r = [sum(G[k] * G[k + j] for k in range(M - j)) for j in range(M)]
    normE = abs(p[0] - Fr(r[0], SC * SC)) + 2 * sum(abs(p[j] - Fr(r[j], SC * SC)) for j in range(1, M))
    c = [Fr(0)] * (M + 1)
    for k in range(jA):
        fa, fm, fb = min(k * D, 1), min((k + Fr(1, 2)) * D, 1), min((k + 1) * D, 1)
        c[k] += D / 6 * (fa + 2 * fm); c[k + 1] += D / 6 * (2 * fm + fb)
    obj = [D - 1 - 2 * c[0]] + [2 * D - 2 * c[j] for j in range(1, M)]
    val = sum(o * v for o, v in zip(obj, h))
    return bool(normE < eta / 2), val, float(normE), float(eta / 2)

if __name__ == '__main__':
    P = json.load(open(sys.argv[1])); Dl = json.load(open(sys.argv[2]))
    assert P['A'] == Dl['A'] and P['a0'] == Dl['a0']
    okp, m, mA, mc = verifie_primal(P)
    print(f"minorant (n = {P['n']}, L_p = {P['Lp']}) : min A_r ≥ {mA:.2e}, min c_k ≥ {mc:.2e} ;"
          f" m*({P['A']}, {P['a0']}) ≥ {m.numerator}/{m.denominator} = {float(m):.8f} :", 'VALIDE' if okp else 'INVALIDE')
    okd, val, nE, h2 = verifie_dual(Dl)
    print(f"majorant (n = {Dl['n']}, support [−{Dl['M'] // Dl['n']}, {Dl['M'] // Dl['n']}]) : ‖E‖ = {nE:.3e} {'<' if okd else '≥'} η/2 = {h2} ;"
          f" m*({Dl['A']}, {Dl['a0']}) ≤ {float(val):.6f} :", 'VALIDE' if okd else 'INVALIDE')
    print('ENCADREMENT CERTIFIÉ :', f"{float(m):.6f} ≤ m*({P['A']}, {P['a0']}) ≤ {float(val):.6f}" if okp and okd else 'ÉCHEC')
    sys.exit(0 if okp and okd else 1)

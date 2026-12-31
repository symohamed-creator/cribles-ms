# certif_bord.py — certificats rationnels exacts de m*(A, α₀), atome au bord compris (4.C.154).
#   python3 certif_bord.py primal SOL.npy A α₀ n L_p      → certificat_primal.json
#   python3 certif_bord.py dual   SOL.npy A α₀ n L  η_num η_den  → certificat_dual.json
# Primal : mélange 1e−8 avec le peigne sûr, rationalisation sur 2^−60, vérification en rationnels et en intervalles
# (mpmath.iv, 60 chiffres) pour π et cos(2πm/N). Dual : rationalisation sur 2^−50, h₀ abaissé de η, facteur spectral
# par cepstre, reste E calculé exactement en entiers ; ‖E‖ < η/2 ⇒ T < 0 partout.
import sys, json, numpy as np
from fractions import Fraction as Fr
from mpmath import iv
iv.dps = 60

def parse(v):
    return Fr(v).limit_denominator(10**6) if '/' not in v else Fr(v)

def primal(sol, A, a0, n, Lp):
    D = Fr(1, n); N = int(Lp * n); H = N // 2
    jA = int(A * n); j0 = int(a0 * n)
    assert Fr(jA, n) == A and Fr(j0, n) == a0 and jA <= j0 <= H
    idf = list(range(jA + 1, H + 1)); ida = list(range(jA, H + 1))
    x = np.load(sol); assert len(x) == len(idf) + len(ida)
    lam = 1e-8
    xf = (1 - lam) * np.maximum(x, 0.0); xf[:len(idf)] += lam
    Q = 2 ** 60
    rat = lambda v: Fr(int(round(float(v) * Q)), Q)
    f = [min(Fr(i, n), Fr(1)) for i in range(H + 1)]
    for t, i in enumerate(idf): f[i] = rat(xf[t])
    a = {i: rat(xf[len(idf) + t]) for t, i in enumerate(ida)}
    return certify_primal(f, a, n, Lp, jA, j0)

def certify_primal(f, a, n, Lp, jA, j0):
    D = Fr(1, n); N = int(Lp * n); H = N // 2
    ida = sorted(a)
    assert all(v >= 0 for v in f) and all(v >= 0 for v in a.values())
    assert all(f[i] == min(Fr(i, n), Fr(1)) for i in range(jA + 1))
    assert min(ida) >= jA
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
    m = a[j0]
    return dict(n=n, Lp=Lp, jA=jA, j0=j0, f={str(i): str(f[i]) for i in range(jA + 1, H + 1)},
                a={str(i): str(a[i]) for i in ida}, m=str(m), m_float=float(m), minA=float(minA.a), minc=float(minc.a),
                c0=str(c0), valide=ok)

def dual(sol, A, a0, n, L, eta):
    D = Fr(1, n); M = int(L * n); jA = int(A * n); j0 = int(a0 * n)
    h = np.load(sol); assert len(h) == M
    Qd = 2 ** 50
    hq = [Fr(int(round(float(v) * Qd)), Qd) for v in h]
    hq[j0] = Fr(1, 2)
    for j in range(jA, M):
        if j != j0 and hq[j] < 0: hq[j] = Fr(0)
    hq[0] -= eta
    p = [-(hq[0]) - eta / 2] + [-v for v in hq[1:]]
    pf = np.array([float(v) for v in p])
    K = 1 << 17
    cc = np.zeros(K); cc[0] = pf[0]; cc[1:M] = pf[1:]; cc[K - M + 1:] = pf[1:][::-1]
    Pg = np.fft.fft(cc).real
    assert Pg.min() > 0, Pg.min()
    cep = np.fft.ifft(np.log(Pg))
    cau = np.zeros(K, dtype=complex); cau[0] = cep[0] / 2; cau[1:K // 2] = cep[1:K // 2]
    g = np.fft.ifft(np.exp(np.fft.fft(cau))).real[:M]
    SC = 2 ** 44
    G = [int(round(v * SC)) for v in g]
    return certify_dual(hq, G, SC, eta, n, jA, j0)

def certify_dual(hq, G, SC, eta, n, jA, j0):
    D = Fr(1, n); M = len(hq)
    assert hq[j0] == Fr(1, 2) and all(hq[j] >= 0 for j in range(jA, M))
    p = [-(hq[0]) - eta / 2] + [-v for v in hq[1:]]
    r = [sum(G[k] * G[k + j] for k in range(M - j)) for j in range(M)]
    den = SC * SC
    normE = abs(p[0] - Fr(r[0], den)) + 2 * sum(abs(p[j] - Fr(r[j], den)) for j in range(1, M))
    c = [Fr(0)] * (M + 1)
    for k in range(jA):
        fa, fm, fb = min(k * D, 1), min((k + Fr(1, 2)) * D, 1), min((k + 1) * D, 1)
        c[k] += D / 6 * (fa + 2 * fm); c[k + 1] += D / 6 * (2 * fm + fb)
    obj = [D - 1 - 2 * c[0]] + [2 * D - 2 * c[j] for j in range(1, M)]
    val = sum(o * v for o, v in zip(obj, hq))
    ok = bool(normE < eta / 2)
    return dict(n=n, M=M, jA=jA, j0=j0, h=[str(v) for v in hq], g=[str(v) for v in G], g_scale=SC, eta=str(eta),
                normE=str(normE), normE_float=float(normE), borne=str(val), borne_float=float(val), valide=ok)

if __name__ == '__main__':
    mode, sol = sys.argv[1], sys.argv[2]
    A, a0 = Fr(sys.argv[3]), Fr(sys.argv[4]); n = int(sys.argv[5]); L = int(sys.argv[6])
    if mode == 'primal':
        cert = primal(sol, A, a0, n, L)
        print(f"primal : min A_r ≥ {cert['minA']:.3e}, min c_k ≥ {cert['minc']:.3e} ; m*({A}, {a0}) ≥ {cert['m']} = {cert['m_float']:.8f} :",
              'VALIDE' if cert['valide'] else 'INVALIDE')
    else:
        eta = Fr(int(sys.argv[7]), int(sys.argv[8]))
        cert = dual(sol, A, a0, n, L, eta)
        print(f"dual : ‖E‖ = {cert['normE_float']:.3e} {'<' if cert['valide'] else '≥'} η/2 = {float(eta / 2)} ; m*({A}, {a0}) ≤ {cert['borne_float']:.6f} :",
              'VALIDE' if cert['valide'] else 'INVALIDE')
    out = sys.argv[9] if len(sys.argv) > 9 else f'certificat_{mode}_A{str(A).replace("/", "_")}_n{n}_L{L}.json'
    json.dump(dict(A=str(A), a0=str(a0), **cert), open(out, 'w'))
    print('→', out)

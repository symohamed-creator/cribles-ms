# Certificat rationnel exact du minorant de m*(199/100, 2) (programme primal de lp_platitude.py).
# Données : primal_x.npy (solution flottante). On reproduit le mélange λ = 1e−8 avec le peigne sûr,
# on rationalise tout sur la grille 2^−60, puis on vérifie, en rationnels et en arithmétique d'intervalles
# (mpmath.iv, 60 chiffres) pour les cosinus et π :
#   (i)   f_i ≥ 0, a_i ≥ 0 (F ≥ 0), f_i = min(i/100, 1) pour i ≤ 199 (F connu sur [−A, A]) ;
#   (ii)  A_r ≥ 0 pour tout r mod N ;  (iii) c_k > 0 pour 1 ≤ k ≤ N ;  (iv) c_0 ≥ 1 ;
# et l'on donne la masse m = a_200 en rationnel. (ii) et (iii) entraînent c_k ≥ 0 pour tout k ≥ 1.
import numpy as np, json, sys
from fractions import Fraction as Fr
from mpmath import iv, mp
iv.dps = 60
n, Lp = 100, 8
N, H, jA, j0 = Lp * n, Lp * n // 2, 199, 200
D = Fr(1, n)
x = np.load(sys.argv[1] if len(sys.argv) > 1 else 'primal_x.npy')
idx = list(range(jA + 1, H + 1)); nfv = len(idx)
assert len(x) == 2 * nfv
lam = 1e-8
xf = (1 - lam) * np.maximum(x, 0.0); xf[:nfv] += lam          # mélange avec le peigne sûr (f = 1, pas d'atomes)
Q = 2**60
rat = lambda v: Fr(int(round(float(v) * Q)), Q)
f = [min(Fr(i, n), Fr(1)) for i in range(H + 1)]
for t, i in enumerate(idx): f[i] = rat(xf[t])
a = {i: rat(xf[nfv + t]) for t, i in enumerate(idx)}
assert all(v >= 0 for v in f) and all(v >= 0 for v in a.values())
assert all(f[i] == min(Fr(i, n), Fr(1)) for i in range(jA + 1))
def fv(i):
    i = abs(i)
    if i > H: i = 2 * H - i
    return f[i]
s = [(fv(i + 1) - 2 * fv(i) + fv(i - 1)) / D for i in range(H + 1)]
wsym = [1 if i in (0, H) else 2 for i in range(H + 1)]
watom = {i: (1 if i == H else 2) for i in idx}
# cosinus certifiés : cos(2π m/N), m = 0..N−1
pi = iv.pi
ivq = lambda r: iv.mpf(r.numerator) / iv.mpf(r.denominator)
cosm = [iv.cos(2 * pi * iv.mpf(m) / N) for m in range(N)]
sv = [ivq(Fr(wsym[i]) * s[i]) for i in range(H + 1)]          # rationnels convertis en intervalles fins
av = {i: ivq(Fr(watom[i]) * a[i]) for i in idx}
minA = None; minc = None; kmin = None
for k in range(1, N + 1):
    Ak = iv.mpf(1); Sk = iv.mpf(0)
    for i in idx: Ak += av[i] * cosm[(k * i) % N]
    for i in range(H + 1): Sk += sv[i] * cosm[(k * i) % N]
    ck = Ak / Lp - (iv.mpf(Lp) / (4 * pi**2 * k * k)) * Sk
    if minA is None or Ak.a < minA: minA = Ak.a
    if minc is None or ck.a < minc: minc, kmin = ck.a, k
c0 = (1 + sum(Fr(watom[i]) * a[i] for i in idx) + D * (f[0] + f[H] + 2 * sum(f[1:H]))) / Lp
m = a[j0]
ok = (minA > 0) and (minc > 0) and (c0 >= 1)
print(f'min A_r ≥ {float(minA.a):.6e} ; min c_k ≥ {float(minc.a):.6e} (k = {kmin}) ; c_0 − 1 = {float(c0 - 1):.6f}')
print(f'masse certifiée m = a_200 = {float(m):.8f} = {m.numerator}/{m.denominator}')
print('CERTIFICAT PRIMAL', 'VALIDE' if ok else 'INVALIDE')
json.dump(dict(Q=Q, f={str(i): str(f[i]) for i in idx}, a={str(i): str(a[i]) for i in idx},
               m=str(m), m_float=float(m), minA=float(minA.a), minc=float(minc.a), c0=str(c0), valide=bool(ok)),
          open('certificat_primal_199.json', 'w'), indent=0)

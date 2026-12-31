# verifie_certificats.py — vérification autonome des deux certificats du peigne caché (4.C.153, § 5).
# Lit SEULEMENT certificat_primal_199.json et certificat_dual_199.json : aucun programme linéaire, aucune FFT.
# Question (4.C.119.5) : F = δ₀ + min(|α|, 1) sur [−A, A], A = 199/100 ; F ≥ 0 ailleurs ; F̂ = δ₀ + ρ, ρ ≥ 0.
# Quelle masse m* un atome de F peut-il porter en α₀ = 2 ? On prouve 0,5960 ≤ m*(199/100, 2) ≤ 0,6786.
# Arithmétique : fractions exactes partout ; pour le minorant seulement, cos(2πm/800) et π sont encadrés
# par mpmath.iv à 60 chiffres (intervalles à bornes dirigées).
import json, sys
from fractions import Fraction as Fr
from mpmath import iv
iv.dps = 60
n, L = 100, 8                        # pas 1/100, période (primal) ou support [−8, 8] (dual)
D, N, H, jA, j0 = Fr(1, n), L * n, L * n // 2, 199, 200
dossier = sys.argv[1] if len(sys.argv) > 1 else '.'

# ---------- minorant : une mesure F admissible de période 8 avec un atome a_200 en α = 2 ----------
P = json.load(open(f'{dossier}/certificat_primal_199.json'))
idx = list(range(jA + 1, H + 1))
f = [min(Fr(i, n), Fr(1)) for i in range(H + 1)]              # densité aux nœuds i/100, 0 ≤ i ≤ 400
for i in idx: f[i] = Fr(P['f'][str(i)])
a = {i: Fr(P['a'][str(i)]) for i in idx}                      # atomes en i/100 (et en 8 − i/100)
assert all(v >= 0 for v in f) and all(v >= 0 for v in a.values()), 'F doit être positive'
assert all(f[i] == min(Fr(i, n), Fr(1)) for i in range(jA + 1)), 'F doit valoir min(|α|, 1) sur [−A, A]'
fv = lambda i: f[2 * H - abs(i)] if abs(i) > H else f[abs(i)]
s = [(fv(i + 1) - 2 * fv(i) + fv(i - 1)) / D for i in range(H + 1)]   # sauts de pente (densité affine)
ivq = lambda r: iv.mpf(r.numerator) / iv.mpf(r.denominator)
pi = iv.pi
cosm = [iv.cos(2 * pi * iv.mpf(m) / N) for m in range(N)]
sv = [ivq((1 if i in (0, H) else 2) * s[i]) for i in range(H + 1)]
av = {i: ivq((1 if i == H else 2) * a[i]) for i in idx}
minA = minc = None
for k in range(1, N + 1):            # A_k ne dépend que de k mod 800 : k = 1..800 couvre toutes les classes
    Ak = iv.mpf(1) + sum((av[i] * cosm[(k * i) % N] for i in idx), iv.mpf(0))
    Sk = sum((sv[i] * cosm[(k * i) % N] for i in range(H + 1)), iv.mpf(0))
    ck = Ak / L - (iv.mpf(L) / (4 * pi ** 2 * k * k)) * Sk
    minA = Ak.a if minA is None or Ak.a < minA else minA
    minc = ck.a if minc is None or ck.a < minc else minc
c0 = (1 + sum((1 if i == H else 2) * a[i] for i in idx) + D * (f[0] + f[H] + 2 * sum(f[1:H]))) / L
m_bas = a[j0]
ok_p = minA > 0 and minc > 0 and c0 >= 1
# A_r ≥ 0 et c_r > 0 (r = 1..800) donnent c_k ≥ 0 pour tout k (si S_r > 0, c_k croît avec k) ; c_0 ≥ 1 : F̂ − δ₀ ≥ 0.
print(f'minorant : min A_r ≥ {float(minA.a):.3e}, min c_k ≥ {float(minc.a):.3e}, c_0 − 1 = {float(c0 - 1):.4f}')
print(f'           m*(199/100, 2) ≥ a_200 = {m_bas.numerator}/{m_bas.denominator} = {float(m_bas):.8f} :',
      'VALIDE' if ok_p else 'INVALIDE')

# ---------- majorant : une fonction test H = Σ h_j Λ_j, Ĥ ≤ 0, H ≥ 0 hors de [−A, A], H(2) = 1/2 ----------
Dl = json.load(open(f'{dossier}/certificat_dual_199.json'))
h = [Fr(v) for v in Dl['h']]; M = len(h); assert M == N  # h_0 .. h_799, h_800 = 0 : support [−8, 8]
G = [int(v) for v in Dl['g']]; SC = int(Dl['g_scale']); eta = Fr(Dl['eta'])
assert h[j0] == Fr(1, 2), 'H(2) doit valoir 1/2'
assert all(h[j] >= 0 for j in range(jA, M)), 'H doit être ≥ 0 hors de [−A, A]'
# Ĥ ≤ 0  ⟺  T(θ) = h_0 + 2 Σ h_j cos jθ ≤ 0. On vérifie −T − η/2 = |g(e^{iθ})|² + E avec ‖E‖ < η/2, en entiers.
p = [-h[0] - eta / 2] + [-v for v in h[1:]]
r = [sum(G[k] * G[k + j] for k in range(M - j)) for j in range(M)]
den = SC * SC
normE = abs(p[0] - Fr(r[0], den)) + 2 * sum(abs(p[j] - Fr(r[j], den)) for j in range(1, M))
# borne : m ≤ Ĥ(0) − H(0) − ∫_{−A}^{A} H min(|α|, 1) = Σ obj_j h_j (Simpson, exact pour ces quadratiques)
c = [Fr(0)] * (M + 1)
for k in range(jA):
    fa, fm, fb = min(k * D, 1), min((k + Fr(1, 2)) * D, 1), min((k + 1) * D, 1)
    c[k] += D / 6 * (fa + 2 * fm); c[k + 1] += D / 6 * (2 * fm + fb)
obj = [D - 1 - 2 * c[0]] + [2 * D - 2 * c[j] for j in range(1, M)]
m_haut = sum(o * v for o, v in zip(obj, h))
ok_d = normE < eta / 2
print(f'majorant : ‖E‖ = {float(normE):.3e} {"<" if normE < eta / 2 else "≥"} η/2 = {float(eta / 2)} ;',
      f'm*(199/100, 2) ≤ {m_haut.numerator}/{m_haut.denominator} = {float(m_haut):.6f} :',
      'VALIDE' if ok_d else 'INVALIDE')
assert Fr(m_haut) == Fr(Dl['borne']) and m_bas == Fr(P['m'])
print('ENCADREMENT CERTIFIÉ :', f'{float(m_bas):.8f} ≤ m*(199/100, 2) ≤ {float(m_haut):.6f}' if ok_p and ok_d else 'ÉCHEC')
sys.exit(0 if ok_p and ok_d else 1)

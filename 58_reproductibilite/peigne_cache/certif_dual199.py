# Certificat rationnel exact du majorant de m*(199/100, 2) (programme dual de lp_platitude.py).
# H = h_0 Λ_0 + Σ_{j≥1} h_j (Λ_j + Λ_{−j}), Λ_j chapeau de pas Δ = 1/100 centré en jΔ ;
# Ĥ(u) = Δ sinc²(Δu) T(2πΔu), T(θ) = h_0 + 2 Σ_{j≥1} h_j cos jθ ; contraintes : T ≤ 0 sur [0, π],
# h_j ≥ 0 pour j ≥ 199 (H ≥ 0 hors de [−A, A]), h_200 = 1/2 (H(2) = 1/2) ;
# borne : m ≤ Ĥ(0) − H(0) − ∫_{−A}^{A} H min(|α|, 1) = Σ_j obj_j h_j (rationnels exacts).
# Méthode : on rationalise h (grille 2^−50), on abaisse h_0 de η = 1/100, puis on écrit
#   −T(θ) − η/2 = |g(e^{iθ})|² + E(θ),
# g polynôme à coefficients dyadiques (facteur spectral calculé par la méthode du cepstre), E le reste,
# calculé EXACTEMENT en entiers. Si ‖E‖ = |E_0| + 2 Σ |E_j| < η/2, alors T ≤ −(η/2 − ‖E‖) < 0 partout.
import numpy as np, json, sys
from fractions import Fraction as Fr
n, L, jA, j0 = 100, 8, 199, 200
M = L * n                                   # h_0 .. h_{M−1}, h_M = 0
D = Fr(1, n)
h = np.load(sys.argv[1] if len(sys.argv) > 1 else 'dual_h.npy'); assert len(h) == M
Q = 2**50
hq = [Fr(int(round(float(v) * Q)), Q) for v in h]
hq[j0] = Fr(1, 2)
for j in range(jA, M):
    if j != j0 and hq[j] < 0: hq[j] = Fr(0)
eta = Fr(int(sys.argv[2]) if len(sys.argv) > 2 else 1, int(sys.argv[3]) if len(sys.argv) > 3 else 100)
hq[0] -= eta
# objectif exact : obj_0 = D − 1 − 2 c_0, obj_j = 2D − 2 c_j, c_j = ∫_0^A Λ_j(α) min(α, 1) dα (Simpson exact par maille)
c = [Fr(0)] * (M + 1)
for k in range(jA):                         # maille [kΔ, (k+1)Δ]
    a_, m_, b_ = k * D, (k + Fr(1, 2)) * D, (k + 1) * D
    fa, fm, fb = min(a_, 1), min(m_, 1), min(b_, 1)
    c[k] += D / 6 * (fa + 2 * fm)           # chapeau de gauche : poids 1, 1/2, 0
    c[k + 1] += D / 6 * (2 * fm + fb)       # chapeau de droite : poids 0, 1/2, 1
obj = [D - 1 - 2 * c[0]] + [2 * D - 2 * c[j] for j in range(1, M)]
val = sum(o * v for o, v in zip(obj, hq))
# facteur spectral de P(θ) = −T(θ) − η/2 = p_0 + 2 Σ p_j cos jθ
p = [-(hq[0]) - eta / 2] + [-v for v in hq[1:]]
pf = np.array([float(v) for v in p])
K = 1 << 17
cc = np.zeros(K); cc[0] = pf[0]; cc[1:M] = pf[1:]; cc[K - M + 1:] = pf[1:][::-1]
Pg = np.fft.fft(cc).real
print(f'min P (grille {K}) = {Pg.min():.6g}, max P = {Pg.max():.6g}')
assert Pg.min() > 0
cep = np.fft.ifft(np.log(Pg))
cau = np.zeros(K, dtype=complex); cau[0] = cep[0] / 2; cau[1:K // 2] = cep[1:K // 2]
gfull = np.fft.ifft(np.exp(np.fft.fft(cau)))      # coefficients de g (minimum de phase)
g = gfull.real[:M]
print(f'queue du facteur spectral au-delà du degré {M - 1} : {np.abs(gfull[M:K//2]).max():.3e}')
SC = 2**44
G = [int(round(v * SC)) for v in g]
# |g|² = r_0 + 2 Σ r_j cos jθ, r_j = Σ_k g_k g_{k+j}  (entiers exacts, échelle SC²)
Gi = np.array(G, dtype=object)
r = [int(sum(Gi[k] * Gi[k + j] for k in range(M - j))) for j in range(M)]
den = SC * SC
E = [p[j] - Fr(r[j], den) for j in range(M)]
normE = abs(E[0]) + 2 * sum(abs(e) for e in E[1:])
ok = normE < eta / 2
print(f'‖E‖ = {float(normE):.3e}  (doit être < η/2 = {float(eta/2)})')
print(f'borne certifiée : m*(199/100, 2) ≤ {float(val):.6f}')
print('CERTIFICAT DUAL', 'VALIDE' if ok else 'INVALIDE')
json.dump(dict(h=[str(v) for v in hq], g=[str(v) for v in G], g_scale=SC, eta=str(eta), normE=str(normE),
               borne=str(val), borne_float=float(val), valide=bool(ok)), open('certificat_dual_199.json', 'w'))

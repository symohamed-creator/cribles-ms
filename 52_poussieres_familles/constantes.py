# Constantes de Hardy–Littlewood / Bateman–Horn des familles, et intégrales de prévision
import numpy as np, math, json, sys
import mpmath as mp
mp.mp.dps = 30
P = 10**7
s = np.ones(P + 1, bool); s[:2] = False
for i in range(2, int(P**.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0].astype(np.float64)
def prod_lin(nu_small, k):
    """∏_p (1 - ν(p)/p)(1 - 1/p)^-k, ν(p) = k pour p hors de nu_small ; queue estimée."""
    lg = 0.0
    for p in pr:
        pass
    p = pr
    nuv = np.full(len(p), float(k))
    for q, v in nu_small.items():
        nuv[p == q] = v
    terms = np.log1p(-nuv / p) - k * np.log1p(-1 / p)
    lg = terms.sum()
    # queue : -(k(k-1)/2) Σ_{p>P} 1/p^2 ≈ -(k(k-1)/2) / (P ln P)
    lg += -(k * (k - 1) / 2) / (P * math.log(P))
    return math.exp(lg)
C = {}
C['jumeaux'] = prod_lin({2: 1}, 2)
C['cousins'] = prod_lin({2: 1}, 2)
C['sexy'] = prod_lin({2: 1, 3: 1}, 2)
C['sophie'] = prod_lin({2: 1}, 2)
C['triplet_026'] = prod_lin({2: 1, 3: 2}, 3)
C['triplet_046'] = prod_lin({2: 1, 3: 2}, 3)
C['quadruplet'] = prod_lin({2: 1, 3: 2}, 4)
# quadratiques : C = facteur(2) × ∏_{p impair} (1 - χ(p)/(p-1)) = facteur(2) × [∏_{p imp}(1 - χ/p)] × ∏_{p imp} (1 - χ/(p-1))/(1 - χ/p)
def kron(D, p):
    # symbole de Kronecker (D|p) pour p premier impair : Euler
    r = pow(int(D) % int(p), (int(p) - 1) // 2, int(p))
    return 0 if r == 0 else (1 if r == 1 else -1)
def corr(D):
    po = pr[1:]
    chi = np.array([kron(D, int(q)) for q in po], dtype=np.float64)
    return math.exp(np.sum(np.log1p(-chi / (po - 1)) - np.log1p(-chi / po)))
# n^2 + 1 : D = -4, χ(2) = 0 ; ∏_{p imp}(1 - χ/p) = 1/L(1,χ_-4) = 4/π ; facteur en 2 : 1
c1 = corr(-4)
C['n2+1'] = 1.0 * (4 / math.pi) * c1
# n^2 + n + 41 : D = -163, χ(2) = -1, L(1,χ) = π/√163 ; ∏_{p imp}(1-χ/p) = (√163/π)/(1 + 1/2) ; facteur en 2 : 2
c2 = corr(-163)
C['euler41'] = 2.0 * (math.sqrt(163) / math.pi) / 1.5 * c2
for k, v in C.items(): print(f"{k:12s} {v:.10f}")
print("2C2 attendu 1.3203236316937391 ; triplets 2.8582485957 ; quadruplets 4.1511808632 ; n2+1 1.3728134628")
json.dump(C, open('resultats/constantes.json', 'w'), indent=1)

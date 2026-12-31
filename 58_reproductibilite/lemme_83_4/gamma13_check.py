# Compare les sommes A_k (k = 1..6, comptage de points par gamma13_verif.c) au lemme 83.4
# et au lemme 83.19 : A_m = -tr(T_q | S_{m+2}(Gamma1(3))) - Ell_m - Cusp_m.
#   f = eta(t)^6 eta(3t)^6 (poids 6), g = forme CM de poids 7 (a_p = pi^6 + pibar^6),
#   h = f * (3E2(3t) - E2(t))/2 (poids 8 ; S_8(Gamma0(3)) est de dimension 1).
import numpy as np
QMAX = 5001; N = QMAX + 1
def jacobi_cube(n):           # E(q)^3 = sum (-1)^k (2k+1) q^{k(k+1)/2}
    c = np.zeros(n, dtype=object); k = 0
    while k*(k+1)//2 < n:
        c[k*(k+1)//2] += (-1)**k * (2*k+1); k += 1
    return c
def mul(a, b, n):
    a = np.array(a[:n], dtype=np.int64); b = np.array(b[:n], dtype=np.int64)
    return np.convolve(a, b)[:n]
E3 = jacobi_cube(N)
E6 = mul(E3, E3, N)
E6_3 = np.zeros(N, dtype=np.int64); E6_3[::3] = E6[:(N+2)//3]
F = mul(E6, E6_3, N)                     # f/q, coefficients ~1e10 : int64 suffit
af = lambda n: int(F[n-1])
assert [af(n) for n in range(1, 8)] == [1, -6, 9, 4, 6, -54, -40]
sig = np.zeros(N, dtype=object)
for d in range(1, N):
    sig[d::d] += d
Ecoef = [1] + [12*(int(sig[n]) - (3*int(sig[n//3]) if n % 3 == 0 else 0)) for n in range(1, N)]
# h/q = (f/q) * E, en entiers Python (coefficients ~1e13)
Fl = [int(x) for x in F]
def ah(n):  # coefficient de q^n dans f*E
    m = n - 1
    return sum(Fl[i]*Ecoef[m-i] for i in range(m+1))
assert [ah(n) for n in range(1, 6)] == [1, 6, -27, -92, 390]
def ag(p):  # a_p(g) = pi^6 + pibar^6 si p = 1 mod 3, 0 sinon
    if p % 3 != 1: return 0
    for a in range(1, 2*int(p**0.5)+3):
        for b in range(0, a+1):
            if a*a - a*b + b*b == p:
                x, y = 1, 0        # (x + y w)(a + b w), w^2 = -1 - w
                for _ in range(6):
                    x, y = x*a - y*b, x*b + y*a - y*b
                return 2*x - y      # trace de x + y w
    raise ValueError(p)
bad = 0; nq = 0
for line in open('gamma13_sums.txt'):
    q, A1, A2, A3, A4, A5, A6, ainf = map(int, line.split())
    if q < 7: continue
    eps = 1 if q % 3 == 1 else -1
    c3 = ainf**3 - 3*q*ainf
    g = ag(q); h = ah(q)
    if eps == 1:
        exp = (-2, -(q+2), -c3-2, -af(q)-q*q-2, -2-q*c3-g, -2-(g+q**3)-h)
    else:
        exp = (0, q-2, 0, -af(q)-q*q-2, 0, -2+q**3-h)
        if ainf != 0: exp = None
    ok = exp == (A1, A2, A3, A4, A5, A6)
    nq += 1; bad += (not ok)
    if not ok: print('ECHEC', q, (A1, A2, A3, A4, A5, A6), exp)
print(f'{nq} premiers de 7 a {q} : {bad} echec(s) pour A1..A6')

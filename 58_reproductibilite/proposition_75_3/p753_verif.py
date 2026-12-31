# 4.C.153.1 : contrôle de log(φ(n)/n) = −2 arsinh(c/(2√n)) (φ(n) solution de y + c√y = n)
# et de la majoration |r_n(s)| ≤ K_c(|s|) n^(−3/2), à 40 chiffres.
import mpmath as mp
mp.mp.dps = 40
c = mp.mpf('1.7')
for n in [1, 2, 5, 50, 1000]:
    phi = (mp.sqrt(c**2 + 4*n) - c)**2 / 4
    print(n, mp.nstr(mp.log(phi/n) + 2*mp.asinh(c/(2*mp.sqrt(n))), 3), mp.nstr(phi + c*mp.sqrt(phi) - n, 3))
def r(n, s):
    a = mp.asinh(c/(2*mp.sqrt(n))); return mp.exp(2*s*a) - 1 - c*s/mp.sqrt(n) - c**2*s**2/(2*n)
def K(S): return c**3*S/24 + c**4*S**2/12 + c**3*S**3*mp.e**(c*S)/6
ok = all(abs(r(n, s)) <= K(abs(s)) * mp.mpf(n)**-1.5 for s in [mp.mpc(0.3, 5), mp.mpc(-0.45, 2), mp.mpc(2, -7), mp.mpc(0.9, 0.1)] for n in [1, 2, 3, 10, 100, 10**4, 10**6])
print('majoration du reste :', 'vérifiée' if ok else 'ÉCHEC')

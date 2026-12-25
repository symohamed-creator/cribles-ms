# Contrôle : la transformée de Fourier de J(u,v) vaut q^(3/2)·psi(a)psi(b)psi(a+b) pour q ≡ 1 (mod 4).
import cmath
for q in (5,13,17,29):
    psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
    J=[[sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q)) for v in range(q)] for u in range(q)]
    w=cmath.exp(-2j*cmath.pi/q); err=0
    for a in range(q):
        for b in range(q):
            F=sum(J[u][v]*w**((a*u+b*v)%q) for u in range(q) for v in range(q))
            err=max(err,abs(F-q**1.5*psi(a)*psi(b)*psi(a+b)))
    print("q =",q," écart maximal sur les",q*q,"fréquences :",f"{err:.1e}")

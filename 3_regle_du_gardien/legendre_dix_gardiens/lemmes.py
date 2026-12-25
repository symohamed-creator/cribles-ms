# Contrôle des deux lemmes.
# 1) J(λu, λv) = ψ(λ)·J(u, v) : la « règle du signe » est un changement d'étiquette.
# 2) Σ_s ψ(s − r1)ψ(s − r2) = −1 pour r1 ≠ r2 : à deux colonnes, la somme du « quatrième point » est constante.
for q in (5,13,17,29,37,41):
    psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
    J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
    ok1=all(J(l*u%q,l*v%q)==psi(l)*J(u,v) for l in range(1,q) for u in range(1,q) for v in range(1,q) if u!=v)
    ok2=all(sum(psi(s-r1)*psi(s-r2) for s in range(q))==-1 for r1 in range(q) for r2 in range(q) if r1!=r2)
    print(q,ok1,ok2)

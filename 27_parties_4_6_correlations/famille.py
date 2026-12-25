# Identité exacte pour une famille criblée (A_q = résidus permis) et loi de dimension κ.
# Test : jumeaux (n, n+2), z = 1000 ; premiers (κ = 1) pour comparaison.
import numpy as np, math
M=10**6; z=1000
s=np.ones(M+1,bool); s[:2]=False
for p in range(2,int(M**.5)+1):
    if s[p]: s[p*p::p]=False
P=np.nonzero(s)[0]; Pz=P[P<=z]
def run(nu_of, name):
    # densité δ, série 𝔖_f(h) = Π_q q|A∩(A−h)|/|A|², poids G_f
    delta=1.0
    S=np.ones(M+1)
    w=np.ones(M+1)
    for q in Pz:
        q=int(q); A=set(range(q))-set(nu_of(q))
        delta*=len(A)/q
        inter=np.array([len(A & set((a-h)%q for a in A)) for h in range(q)],float)
        loc=q*inter/len(A)**2
        S*=loc[np.arange(M+1)%q]
        nu=q-len(A)
        w[q::q]*=nu/(q-nu)
        if q*q<=M: w[q*q::q*q]=0
    for p in P[P>z]: w[int(p)::int(p)]=0
    w[0]=0; G=np.cumsum(w)
    a=S-1; a[0]=0
    A1=np.cumsum(a); A2=np.cumsum(np.arange(M+1)*a)
    print(name, "δ = %.6f"%delta)
    for H in (100,1000,10**4,10**5,10**6):
        T=H*A1[H-1]-A2[H-1]
        lam=1+delta*((2*T)/H-1)
        print("  H=%.0e  λ=%.4f  (1−λ)/δ=%.3f  G_f(H)=%.3f  κ=%.3f"%(H,lam,(1-lam)/delta,G[H],(1-lam)/delta-G[H]))
run(lambda q:[0], "premiers criblés (κ=1)")
run(lambda q:[0] if q==2 else [0,q-2], "jumeaux criblés (κ=2)")

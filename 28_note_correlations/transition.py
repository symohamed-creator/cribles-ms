# Transition des criblés : λ_z(z^u) ≈ 1 − e^{−γ}∫_0^u ρ − V(z)[c1 ρ(u) + κ],  κ = ln 2π − 1 − Σ ln p/(p(p−1)) (bloc net)
import math
g=0.5772156649; c1=g+0.7553666110; kap=math.log(2*math.pi)-1-0.7553666110
du=1e-4; n=int(9/du)+1; rho=[1.0]*n
for i in range(int(1/du)+1,n): rho[i]=rho[i-1]-du*rho[i-int(1/du)]/(i*du)
cr=[0.0]*n
for i in range(1,n): cr[i]=cr[i-1]+rho[i]*du
res={1000:(0.08097,[0.5165,0.3368,0.2031,0.1151,0.0608,0.0306]),10000:(0.06088,[0.6358,0.4942,0.3592,0.2500,0.1690,0.1096]),100000:(0.04875,[0.7083,0.5945,0.4825,0.3736,0.2819,0.2090])}
print("κ (bloc net) = %.4f"%kap)
for z,(V,lams) in res.items():
    out=[]
    for e,l in zip(range(2,8),lams):
        u=e/math.log10(z); i=int(round(u/du))
        p0=1-math.exp(-g)*cr[i]; p1=p0-V*(c1*rho[i]+kap)
        out.append("u=%.2f λ=%.4f ordre1 %.4f ordre2 %.4f"%(u,l,p0,p1))
    print("z=%d (V=%.4f)"%(z,V)); print("   "+"\n   ".join(out))

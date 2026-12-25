# (a) Ω_z(z^v) contre L∫_0^v ρ + c_Ω ρ(v) ; (b) c_Ω + I_Ψ = γ + ln 2π + D_w (bloc net)
import numpy as np, math
exec(open('exact.py').read().split("out={}")[0].replace("N=int(sys.argv[1]) if len(sys.argv)>1 else 10**7","N=10**7"))
g=0.5772156649015329
du=1e-4; n=int(9/du)+1; rho=np.ones(n)
for i in range(int(1/du)+1,n): rho[i]=rho[i-1]-du*rho[i-int(1/du)]/(i*du)
cr=np.concatenate([[0],np.cumsum(rho[1:])*du])
# I_Ψ = ∫_0^∞ (Ψ(t) − 1_{t<1}) dt/t
t=np.exp(np.linspace(math.log(1e-7),0,2000001)); f=(Psi(t)-1)
I0=np.trapezoid(f,np.log(t)); I1=1.0  # ∫_1^∞ (1/t) dt/t = 1
IPsi=I0+I1
print("I_Ψ (bloc net) = %.5f"%IPsi)
for z in (1000,10000,100000):
    w,V=omega(z); Om=np.cumsum(w); L=math.log(z)
    ys=[int(z**0.5),int(z**0.8),z]
    cO=np.mean([Om[y]-math.log(y) for y in ys])
    print("z=%d : c_Ω ≈ %.4f (y=z^0.5,z^0.8,z : %s) ; c_Ω+I_Ψ = %.4f (prévu %.4f)"%(z,cO," ".join("%.4f"%(Om[y]-math.log(y)) for y in ys),cO+IPsi,g+math.log(2*math.pi)-1))
    for v in (0.5,1.0,1.25,1.5,1.75,2.0,2.33):
        y=int(z**v)
        if y>N: break
        i=int(round(v/du)); pred=L*cr[i]+cO*rho[i]
        print("    v=%.2f Ω=%.4f prévu %.4f écart %+.4f (×L : %+.3f)"%(v,Om[y],pred,Om[y]-pred,(Om[y]-pred)*L))

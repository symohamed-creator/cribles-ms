import numpy as np, math
g=0.5772156649015329; c1=g+0.7553666110; Dw=-1; kap=math.log(2*math.pi)+Dw-0.7553666110
K=g+math.log(2*math.pi)+Dw
du=1e-4; n=int(9/du)+1; rho=np.ones(n)
for i in range(int(1/du)+1,n): rho[i]=rho[i-1]-du*rho[i-int(1/du)]/(i*du)
cr=np.concatenate([[0],np.cumsum(rho[1:])*du])
out=np.load("exact.npy",allow_pickle=True).item()
print("K = γ+ln2π+D_w = %.4f"%K)
for z,(V,res) in out.items():
    eo=[];en=[];e1=[]
    for H,l in res:
        u=math.log(H)/math.log(z); i=int(round(u/du))
        p1=1-math.exp(-g)*cr[i]
        po=p1-V*(c1*rho[i]+kap); pn=p1-V*K*rho[i]
        eo.append((l-po)/V); en.append((l-pn)/V); e1.append((l-p1)/V)
        print("  z=%6d u=%.2f λ=%.4f  ordre1 %+.3fV  ancien %+.3fV  nouveau %+.3fV"%(z,u,l,(l-p1)/V,(l-po)/V,(l-pn)/V))
    print("z=%d : max|écart|/V  ancien %.3f  nouveau %.3f"%(z,max(map(abs,eo)),max(map(abs,en))))

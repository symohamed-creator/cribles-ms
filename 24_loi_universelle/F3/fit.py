import json, numpy as np
R=json.load(open('spec.json'))
for n in (14,15,16):
    X=[];Y=[]
    for hp in range(1,9):
        for d,ev,l in R[f"{n}_{hp}"]:
            if hp-d>=1: X.append(hp-d); Y.append(l)
    X=np.array(X);Y=np.array(Y); s,a=np.polyfit(X,Y,1)
    r=Y-(a+s*X)
    beta=(1-a)/(-s)
    print(f"n={n}: pente {s:.4f} (1/n = {1/n:.4f}), 1/pente = {-1/s:.2f}, beta={beta:.2f}, résidu rms {r.std():.4f}, max {abs(r).max():.4f}, points {len(X)}")
    # moyenne par k=hp-d
    for k in range(1,8):
        v=[l for hp in range(1,9) for d,ev,l in R[f"{n}_{hp}"] if hp-d==k]
        print("  k",k,"moy %.3f  min %.3f max %.3f  N=%d  prévu 1-(k+%.2f)/n=%.3f"%(np.mean(v),min(v),max(v),len(v),beta,1-(k+beta)/n))

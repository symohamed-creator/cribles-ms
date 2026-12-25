import numpy as np, math, cmath
Hs=[1000,3000,10000,30000,100000]
def load(H):
    out={}
    for blk in open(f'K{H}.txt').read().split('Q ')[1:]:
        rows=blk.strip().split('\n'); q=int(rows[0].split()[0])
        out[q]=np.array([[float(x) for x in r.split()] for r in rows[1:]])
    return out
data={H:load(H) for H in Hs}
for q in (13,17):
    g=2 if q==13 else 3
    lg={pow(g,j,q):j for j in range(q-1)}
    print(f'\nq={q}  (max_t |T_chi(t)| / H)')
    print('ordre de chi | '+' | '.join(f'H={H}' for H in Hs)+' | pente log-log')
    for k in range(q-1):
        o=(q-1)//math.gcd(k,q-1)
        vals=[]
        for H in Hs:
            K=data[H][q]; m=0
            for t in range(2,q):
                T=sum(cmath.exp(-2j*math.pi*k*lg[u]/(q-1))*K[u][t*u%q] for u in range(1,q))
                m=max(m,abs(T))
            vals.append(m/H)
        sl=math.log(vals[-1]/vals[-2])/math.log(Hs[-1]/Hs[-2]) if vals[-2]>0 else float('nan')
        par='pair' if k%2==0 else 'impair'
        if k%2==0 or k==1: print(f'k={k:2d} ordre {o:2d} {par:6s} | '+' | '.join(f'{v:.4g}' for v in vals)+f' | {sl:+.2f}')

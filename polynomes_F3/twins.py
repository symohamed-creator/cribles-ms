from lib3 import *
import numpy as np
def add(c,h,n):
    # c codes (monic deg n), h small poly as digit list (deg<n)
    d=digits(c,n)
    for i,hc in enumerate(h): d[i]=(d[i]+hc)%3
    return sum(d[i]*3**i for i in range(n+1))
def name(h):
    t=[]
    for i,cf in reversed(list(enumerate(h))):
        if cf==0: continue
        m={0:'',1:'x'}.get(i,'x^%d'%i)
        co='' if (cf==1 and i>0) else ('2' if cf==2 and i>0 else str(cf))
        t.append(co+m if m else co)
    return ' + '.join(t)
def polydiv_roots(h): return [t for t in range(3) if sum(cf*t**i for i,cf in enumerate(h))%3==0]
HS={'1':[1],'x':[0,1],'x²+1':[1,0,1],'x²+x':[0,1,1],'x³−x':[0,2,0,1],'x(x²+1)':[0,1,0,1],'x⁴−x²':[0,0,2,0,1],'(x³−x)(x²+1)':[0,2,0,0,0,1]}
for n in (10,12):
    c=irr(n); s=set(c.tolist())
    res={}
    for k,h in HS.items():
        cc=add(c,h,n); res[k]=int(np.isin(cc,c).sum())
    base=res['1']
    print(n,{k:(v,round(v/base,3)) for k,v in res.items()})

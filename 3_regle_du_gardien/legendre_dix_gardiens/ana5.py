import re,numpy as np,sys
def ana(f,p,show=True):
    L=lambda a:0 if a%p==0 else (1 if pow(a%p,(p-1)//2,p)==1 else -1)
    Jp=lambda u,v:sum(L(s)*L(s+u)*L(s+v) for s in range(p))
    R=[]
    for l in open(f):
        m=re.match(r"disposition \((\d+), (\d+)\) poids (\d+) : A = ([-+0-9.]+)",l)
        if m: R.append((int(m[1]),int(m[2]),int(m[3]),float(m[4])))
    eq=[r for r in R if r[0]==0 and r[1]==0]; two=[r for r in R if (r[0]==0)!=(r[1]==0) or (r[0]==r[1]!=0)]; dist=[r for r in R if r[0]!=0 and r[1]!=0 and r[0]!=r[1]]
    def fit(rows):
        X=np.array([[1,Jp(r[0],r[1])] for r in rows],float); y=np.array([r[3] for r in rows]); w=np.array([r[2] for r in rows],float)
        W=np.sqrt(w); c,*_=np.linalg.lstsq(X*W[:,None],y*W,rcond=None); return c
    x0=eq[0][3]; c2=fit(two); c3=fit(dist)
    a=c2[0]/x0; b=c3[0]/x0; f_=1/(1+3*(p-2)*a+(p-2)*(p-3)*b)
    if show: print(f"p={p}: x0={x0:+.6f}  deux: g={c2[0]:+.6f} (pente Jp {c2[1]:+.6f})  distincts: g={c3[0]:+.6f} (pente Jp {c3[1]:+.6f})  a={a:+.4f} b={b:+.4f}  facteur={f_:+.4f}")
    return a,b,f_
for f,p in [(x.split(':')[0],int(x.split(':')[1])) for x in sys.argv[1:]]: ana(f,p)

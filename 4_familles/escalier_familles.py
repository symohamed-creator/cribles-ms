# LISEZMOI : compte les familles marche par marche entre carres de premiers (partie 4).
import numpy as np
M=40_000_000          # crible
X=20_000_000          # haut de l'escalier (2p+1 <= M couvert)
s=np.ones(M+1,dtype=bool); s[:2]=False
for i in range(2,int(M**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.flatnonzero(s).astype(np.int64)
isp=s
prim=P[P<=X]
jum = prim[isp[prim+2]]
cous= prim[isp[prim+4]]
sg  = prim[isp[2*prim+1]]
sur = P[(P<=X)&(P%2==1)&isp[np.maximum((P[(P<=X)]*0+ (P[P<=X]-1)//2),0)]] if False else None
q=P[(P<=X)&(P>2)]; sur=q[isp[(q-1)//2]]
fams={'premiers':prim,'jumeaux':jum,'cousins':cous,'Sophie Germain':sg,'premiers surs':sur}
b=P[P*P<=X]                       # bornes de marches
print("marches completes :",len(b)-1,"  jusqu'a",b[-1],"^2 =",b[-1]**2)

from math import log
lo=(b[:-1]**2).astype(float); hi=(b[1:]**2).astype(float)
def integ(f,a,c,n=200):
    t=np.linspace(a,c,n); return np.trapezoid(f(t),t,axis=0)
C2=0.6601618158468696
t=np.linspace(0,1,400)[:,None]
def att(dens): 
    T=lo+ (hi-lo)*t
    return np.trapezoid(dens(T),T,axis=0)
attendu={
 'premiers': att(lambda T: 1/np.log(T)),
 'jumeaux' : att(lambda T: 2*C2/np.log(T)**2),
 'cousins' : att(lambda T: 2*C2/np.log(T)**2),
 'Sophie Germain': att(lambda T: 2*C2/(np.log(T)*np.log(2*T))),
 'premiers surs' : att(lambda T: 2*C2/(np.log(T)*np.log(T/2))),
}
print(f"\n{'famille':16s} {'min/marche':>11s} {'marche du min':>14s} {'vides':>6s}   obs/attendu (p>1000)")
cnts={}
for nom,A in fams.items():
    c=np.diff(np.searchsorted(A,b**2)); cnts[nom]=c
    k=int(np.argmin(c)); nv=int((c==0).sum())
    m=b[:-1]>1000; r=c[m]/attendu[nom][m]
    print(f"{nom:16s} {c.min():11d} {str(b[k])+'^2':>14s} {nv:6d}   min {r.min():.2f}  max {r.max():.2f}  moy {r.mean():.3f}")
np.savez('/tmp/esc.npz',b=b,**{k.replace(' ','_'):v for k,v in cnts.items()})
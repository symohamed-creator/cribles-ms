# -*- coding: utf-8 -*-
"""Spectre exact a H fini de la matrice d'interaction des colonnes (lemme 9.12.2).
   Diagonalise K_H pour N=30 et montre la levee de degenerescence.
   Usage : python3 spectreH.py"""
import numpy as np
from math import gcd, log
N=30; COL=[a for a in range(1,N+1) if gcd(a,N)==1]; PH=len(COL); RHO=N/PH
HMAX=400000
sieve=np.ones(HMAX+1,dtype=bool); sieve[:2]=False
for i in range(2,int(HMAX**.5)+1):
    if sieve[i]: sieve[i*i::i]=False
PR=np.nonzero(sieve)[0]
CN=0.938896804759992   # prod_{p>=7} (1-1/(p-1)^2), valeur exacte
S=np.full(HMAX+1,CN)
for q in PR:
    if q>=7: S[q::q]*= (q-1)/(q-2)
S[1::2]=0.0
hh=np.arange(1,HMAX); cls=hh%N
def mat(H):
    w=(H-hh[:H-1])*(S[1:H]-1.0); c=cls[:H-1]
    W=np.bincount(c,weights=w,minlength=N)
    F=np.array([W[k%N]+W[(-k)%N] for k in range(N)])
    M=np.zeros((PH,PH))
    for i,a in enumerate(COL):
        for j,b in enumerate(COL):
            if i!=j: M[i,j]=RHO*F[(b-a)%N]/H
    return M
def vm(m):
    d=m;f=[];q=2
    while q*q<=d:
        if d%q==0:
            f.append(q)
            while d%q==0: d//=q
        q+=1
    if d>1: f.append(d)
    return log(f[0]) if len(f)==1 else 0.0
def phi(m):
    r=m;d=m;q=2
    while q*q<=d:
        if d%q==0:
            r-=r//q
            while d%q==0: d//=q
        q+=1
    if d>1: r-=r//d
    return r
Minf=np.zeros((PH,PH))
for i,a in enumerate(COL):
    for j,b in enumerate(COL):
        if i!=j: Minf[i,j]=-vm(N//gcd(b-a,N))/phi(N//gcd(b-a,N))
print("   H      chi0      cond3     cond5 (triplet)            cond15 (triplet)          ecart max  ecart matrice")
for H in (120,300,600,1200,2400,4800,9600,19200,38400,76800,153600,300000):
    M=mat(H); l=np.sort(np.linalg.eigvalsh(M))
    print("%7d  %+.4f  %+.4f   %s  %s   %.4f   %.4f"%(H,l[0],l[1],
        " ".join("%+.4f"%v for v in l[2:5])," ".join("%+.4f"%v for v in l[5:8]),
        np.abs(l-np.sort(np.linalg.eigvalsh(Minf))).max(), np.abs(M-Minf).max()))
print("\n   H     etalement du triplet cond 5   cond 15     H x etalement")
for H in (600,1200,2400,4800,9600,19200,38400,76800,153600):
    l=np.sort(np.linalg.eigvalsh(mat(H)))
    s5=l[4]-l[2]; s15=l[7]-l[5]
    print("%7d        %.5f              %.5f      %6.1f  %6.1f"%(H,s5,s15,H*s5,H*s15))
print("\nparite des vecteurs propres sous a -> N-a (H = 2400)")
M=mat(2400); w,v=np.linalg.eigh(M)
perm=[COL.index((N-a)%N) for a in COL]
for k in range(PH):
    u=v[:,k]; print("   valeur propre %+.4f  :  <u, u(-a)> = %+.3f"%(w[k], float(u@u[perm])))

# Test hors échantillon de la loi de Legendre : q = 29 (3 n'est pas un carré modulo 29), roue 174. Six triplets aux valeurs extrêmes de J.
import sys,itertools,json
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
from math import log
q=int(sys.argv[1]); N=6*q
def psi(a): a%=q; return 0 if a==0 else (1 if pow(a,(q-1)//2,q)==1 else -1)
def J(u,v): return sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
P=sorted(((J(6*u,6*v),u,v) for u in range(1,q) for v in range(u+1,q)))
sel=P[:3]+P[-3:]; out=[]
for j,u,v in sel:
    k=runf(N,6*u,6*v,N*100000)[0]; out.append((j,u,v,k)); print(j,u,v,round(k,5),flush=True)
base=1.5*(log(q)/(q-1))**2
import numpy as np
a=np.array(out); A=np.sum(a[:,0]*(a[:,3]-base))/np.sum(a[:,0]**2); print('q=%d base %.5f A(roue 6q)=%.5f'%(q,base,A))

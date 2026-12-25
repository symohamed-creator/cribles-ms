# V(∞) corrigé : couples d2d3 = ℓ premier + tranches (1,·,1) et (1,1,·), comparé à tw4 (H = 1e8)
# usage : python3 -I vinf.py   (tw4 compilé dans le même dossier)
import numpy as np, subprocess, os
from math import log, gcd
M=10**8; s=np.ones(M+1,bool); s[:2]=0
for i in range(2,int(M**.5)+1):
    if s[i]: s[i*i::i]=0
P=np.nonzero(s)[0].astype(float)
def prod(N,f): q=P[(P>2)&(N%P!=0)]; return float(np.exp(np.sum(np.log(f(q)))))
def phi(n): return sum(1 for k in range(1,n+1) if gcd(k,n)==1)
def lam_phi(m):
    if m<2: return 0
    p=min(d for d in range(2,m+1) if m%d==0); y=m
    while y%p==0: y//=p
    return log(p)/phi(m) if y==1 else 0
def vinf(N,c):
    CN=prod(N,lambda q:1-1/(q-1)**2); kap=(phi(N)/N)**2/CN*lam_phi(N//gcd(c,N))
    q=P[(P>2)&(N%P!=0)]; sig=float(np.sum(np.log(q)/((q-1)*(q-2))))
    E=phi(N)/N*prod(N,lambda q:1-1/(q-2)**2)
    return -2*kap*sig, -E*(lam_phi(N//gcd(c-2,N))+lam_phi(N//gcd(c+2,N)))
here=os.path.dirname(os.path.abspath(__file__))
for N,c in ((30,6),(30,12),(210,60),(210,84),(210,72)):
    a,b=vinf(N,c)
    out=subprocess.run([os.path.join(here,'tw4'),str(N),str(c),'100000001'],capture_output=True,text=True).stdout.split()
    rows=[out[i:i+3] for i in range(0,len(out),3)]; last=rows[-1]
    print(f"N={N} c={c}: prévu {a+b:+.5f} (couples {a:+.5f}, tranches {b:+.5f}) ; calculé V(1e8) = {float(last[1])-float(last[2]):+.5f}")

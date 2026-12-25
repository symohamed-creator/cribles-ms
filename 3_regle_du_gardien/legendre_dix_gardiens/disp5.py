# Facteur exact d'un gardien p (q = 5) : amplitudes du terme en J par disposition modulo p, sur tous les triplets (6 paires u<v),
# dispositions réduites par symétrie (échange, changement de base, miroir), puis identité de trilinéarité.
# usage (depuis pistes5) : python3 disp5.py p m
import sys, itertools
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
q=5; p=int(sys.argv[1]); m=int(sys.argv[2]); N=6*q*p
psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
UV=[(u,v) for u in range(1,q) for v in range(u+1,q)]
def crt(d,u):
    for c in range(0,N,6):
        if c%p==d%p and c%q==u%q: return c
def canon(d1,d2):
    best=None
    for a,b in [(d1,d2),(d2,d1)]:
        for x,y in [(a,b),(-a,b-a),(-b,a-b)]:
            for s in (1,-1):
                t=((s*x)%p,(s*y)%p); t=tuple(sorted(t))
                if best is None or t<best: best=t
    return best
cls={}
for d1 in range(p):
    for d2 in range(p):
        n=sum(1 for i in range(p) if i%p and (i+d1)%p and (i+d2)%p)
        if n==0: continue
        c=canon(d1,d2); cls.setdefault(c,[0,0,(d1,d2)]); cls[c][0]+=n; cls[c][1]+=1
res={}
for c,(w,cnt,(d1,d2)) in sorted(cls.items()):
    xs=[];ys=[]
    for u,v in UV:
        xs.append(J(u,v)); ys.append(runf(N,crt(d1,u),crt(d2,v),N*m)[0])
    mx=sum(xs)/len(xs); my=sum(ys)/len(ys)
    A=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
    res[c]=A; print(f"disposition {c} poids {w} : A = {A:+.6f}",flush=True)
AN=sum(cls[c][0]*res[c] for c in cls)/(p-1)
print(f"q=5 p={p} (p/5)={psi(p):+d} m={m} : A_N reconstruit = {AN:.6f} ; facteur A_pN(0,0)/A_N = {res[(0,0)]/AN:+.4f}",flush=True)

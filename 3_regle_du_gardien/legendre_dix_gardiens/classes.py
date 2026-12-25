# Amplitude du terme en J selon la disposition modulo p (trois égaux, deux égaux, tous distincts), sur des représentants.
import sys
sys.path.insert(0,'/home/claude/baby/pistes5')
from runf import runf
q=int(sys.argv[1]); p=int(sys.argv[2]); m=int(sys.argv[3]); M=6; N=M*p*q
psi=lambda a:0 if a%q==0 else (1 if pow(a%q,(q-1)//2,q)==1 else -1)
J=lambda u,v:sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
P=sorted((J(u,v),u,v) for u in range(1,q) for v in range(u+1,q)); choix=[P[0],P[1],P[-1],P[-2]]
def crt(d,u):
    for c in range(0,N,6):
        if c%p==d%p and c%q==u%q: return c
pats={'trois égaux':[(0,0)],'deux égaux':[(0,1),(0,2),(0,3)],'distincts':[(1,2),(1,3),(2,5%p if p>5 else 4)]}
res={}
for nom,L in pats.items():
    As=[]
    for d1,d2 in L:
        ks=[runf(N,crt(d1,u),crt(d2,v),N*m)[0] for j,u,v in choix]
        As.append(((ks[2]+ks[3])-(ks[0]+ks[1]))/2/(choix[2][0]-choix[0][0]))
    res[nom]=sum(As)/len(As); print(nom,[round(a,6) for a in As],flush=True)
x0,x1,x2=res['trois égaux'],res['deux égaux'],res['distincts']
AN=x0+3*(p-2)*x1+(p-2)*(p-3)*x2
print(f"q={q} p={p} : x1/x0 = {x1/x0:.4f}  x2/x0 = {x2/x0:.4f}  facteur prédit par l'identité = {x0/AN:.4f}")

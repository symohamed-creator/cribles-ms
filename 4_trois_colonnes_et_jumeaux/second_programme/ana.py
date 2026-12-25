import numpy as np, sys
from math import gcd
from itertools import combinations
C2=0.6601618158468696; C3=0.6351663546042712
def setup(N,q):
       P=[p for p in range(5,1300) if all(p%d for d in range(2,int(p**.5)+1)) and N%p]
       fac={n:[p for p in P if n%p==0] for n in range(1,12*N+1)}
       c2=C2;c3=C3;phi=N
       for p in (2,3,q):
              phi=phi//p*(p-1)
              if p>=3: c2/=1-1/(p-1)**2
              if p>=5: c3/=p*p*(p-3)/(p-1)**3
       def g2(h):
              r=c2
              for p in fac[abs(h)]: r*=(p-1)/(p-2)
              return r
       cache={}
       def T(h1,h2):
              k=(h1,h2)
              if k in cache: return cache[k]
              d=h2-h1; r=c3
              s1,s2,s3=set(fac[abs(h1)]),set(fac[abs(h2)]),set(fac[abs(d)])
              for p in s1|s2|s3:
                     n=(p in s1)+(p in s2)+(p in s3)
                     r*= (p-1)/(p-3) if n==3 else (p-2)/(p-3)
              v=r-g2(h1)-g2(h2)-g2(d)+2; cache[k]=v; return v
       return T,phi
def leg(a,q):
       a%=q
       return 0 if a==0 else (1 if pow(a,(q-1)//2,q)==1 else -1)
def run(N,q):
       T,phi=setup(N,q); cols=[[r for r in range(N) if gcd(r,N)==1 and r%6==m] for m in (1,5)]; k=len(cols[0]); nt=k*(k-1)*(k-2)//6
       pred=[];J=[]
       for c in range(2):
              for i,j,l in combinations(range(k),3):
                     a,b,cc=cols[c][i],cols[c][j],cols[c][l]
                     s=sum(T(b+N*y-a-N*x,cc+N*z-a-N*x) for x in range(12) for y in range(12) for z in range(12))
                     pred.append((N/phi)**2/12*s); J.append(sum(leg(t,q)*leg(t+b- a,q)*leg(t+cc-a,q) for t in range(q)))
       pred=np.array(pred);J=np.array(J)
       rows=[]
       for fn in ('mA.txt','mB.txt'):
           for line in open(fn):
                  v=line.split()
                  if int(v[0])!=N: continue
                  nb=int(v[1]);L1=float(v[2]);L3=float(v[3]); d=np.array(v[4:],dtype=float)/nb; per=k+k*(k-1)//2+nt; km=[]
                  for c in range(2):
                      e=d[c*per:(c+1)*per]; E1=e[:k]; E2=np.zeros((k,k)); E2[np.triu_indices(k,1)]=e[k:k+k*(k-1)//2]; E2+=E2.T; E3=e[k+k*(k-1)//2:]
                      for t,(i,j,l) in enumerate(combinations(range(k),3)):
                          m3=E3[t]-E2[i,j]*E1[l]-E2[i,l]*E1[j]- E2[j,l]*E1[i]+2*E1[i]*E1[j]*E1[l]
                          km.append(m3*(phi/N)/12/L3)
                  rows.append(km)
       M=np.array(rows); ns=len(M); print(N,'slabs',ns,'triplets',len(pred))
       b=(M@pred)/(pred@pred); print(' pente mesure/prevision: %.3f ± %.3f'% (b.mean(),b.std(ddof=1)/ns**.5))
       mm=M.mean(0); se=M.std(0,ddof=1)/ns**.5; print(' chi2 par triplet: %.2f'% (((mm-pred)/se)**2).mean())
       for j in sorted(set(J)): print('       J=%+d   n=%d   mesure %.3f ± %.3f   prevu %.3f'%(j, (J==j).sum(),mm[J==j].mean(),M[:,J==j].mean(1).std(ddof=1)/ns**.5,pred[J==j].mean ()))
run(78,13); run(102,17)
def diag(N,q):
       T,phi=setup(N,q); cols=[[r for r in range(N) if gcd(r,N)==1 and r%6==m] for m in (1,5)]; k=len(cols[0]); nt=k*(k-1)*(k-2)//6
       c2=C2
       for p in (3,q): c2/=1-1/(p-1)**2
       P=[p for p in range(5,1300) if all(p%d for d in range(2,int(p**.5)+1)) and N%p]
       def g2(h):
           r=c2
           for p in P:
                  if h%p==0: r*=(p-1)/(p-2)
           return r
       G={h:g2(h)-1 for h in range(1,12*N)}
       pc=[]
       for c in range(2):
           for i,j in combinations(range(k),2):
                  a,b=cols[c][i],cols[c][j]; pc.append(sum(G[abs(b+N*y-a-N*x)] for x in range(12) for y in range(12)))
       pc=np.array(pc); out=[]
       for fn in ('mA.txt','mB.txt'):
           for line in open(fn):
                  v=line.split()
                  if int(v[0])!=N: continue
                  nb=int(v[1]);L1=float(v[2]);L3=float(v[3]); d=np.array(v[4:],dtype=float)/nb; per=k+k*(k-1)//2+nt; cv=[];dens=[]
                  for c in range(2):
                      e=d[c*per:(c+1)*per]; E1=e[:k]; dens.append(E1.mean()/(12*N/phi)/L1)
                      for t,(i,j) in enumerate(combinations(range(k),2)): cv.append(e[k+t]-E1[i]*E1[j])
                  cv=np.array(cv); out.append(((cv@pc)/(pc@pc)/((N/phi)**2*L1**2),np.mean(dens)))
       o=np.array(out); print(N,'cov ratio %.4f ± %.4f'% (o[:,0].mean(),o[:,0].std(ddof=1)/len(o)**.5),' densite/L1: first %.4f mean %.4f last %.4f'%(o[0,1],o[:,1].mean(),o[-1,1]))
diag(78,13); diag(102,17)

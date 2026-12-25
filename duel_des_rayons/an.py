import numpy as np
D=np.loadtxt('m.txt',dtype=np.int64)
p,q,c=D[:,0],D[:,1],D[:,2:]
cols=[a for a in range(1,210) if a%2 and a%3 and a%5 and a%7]
cols=np.array(cols)
sig=np.where(cols%6==1,1,-1)
m=(q*q-p*p)//24
C=c.sum(1); A=(c*sig).sum(1)
Z=A/np.sqrt(C*(8*m-C)/(8*m-1))
print('marches',len(C),'p max',q[-1])
print('moyenne A',A.mean(),' moyenne Z',Z.mean(),' var Z',Z.var())
# prediction Chebyshev: A moyen ≈ -(q-p)/ (ln q) approx? cumulative
Q=np.cumsum(A)
for k in [100,500,1000,2000,4000,len(C)]:
    x=q[k-1]; pred=-(x/np.log(x**2))  # -sqrt(X)/ln X with X=x^2
    print(k,x,'Q=',Q[k-1],' pred -sqrtX/lnX=',round(pred,1),' ratio',round(Q[k-1]/pred,3))
print('Q(m) jamais >=0 ?', (Q>=0).sum())
def corr(a,b): return np.corrcoef(a,b)[0,1]
print('R_Z(1)',corr(Z[:-1],Z[1:]),'R_Z(2)',corr(Z[:-2],Z[2:]),'R_Z2(1)',corr(Z[:-1]**2,Z[1:]**2))
# shuffle null for R_Z(1)
rng=np.random.default_rng(1)
sh=[corr(*(lambda z:(z[:-1],z[1:]))(rng.permutation(Z))) for _ in range(200)]
print('null R_Z(1) sd',np.std(sh))
# MS-30 mother of each 210 column
moth=cols%30
M30=sorted(set(moth)); c30=np.stack([c[:,moth==a].sum(1) for a in M30],1)
x30=c30-c30.mean(1,keepdims=True); E30=(x30**2).sum(1)
x210=c-c.mean(1,keepdims=True); E210=(x210**2).sum(1)
Enew=E210-E30/6
# capacities: daughters of mother a have equal counts of positions approx -> null E[Enew]=sum_a n_a*(5/6)
T=Enew-C*5/6
print('Enew/null moyen',(Enew/(C*5/6)).mean(),' E30/null moyen',(E30/(C*7/8)).mean())
print('Corr(Z^2,T)',corr(Z**2,T),' Corr(Z^2,T/C)',corr(Z**2,T/C))
# null: multinomial redistribution inside mothers
cs=[]
for _ in range(100):
    Tn=np.zeros(len(C))
    for i,a in enumerate(M30):
        n=c30[:,i]
        sim=np.array([rng.multinomial(k,[1/6]*6) for k in n])
        Tn+=((sim-n[:,None]/6)**2).sum(1)
    cs.append(corr(Z**2,Tn-C*5/6))
print('null Corr sd',np.std(cs),'mean',np.mean(cs))
# Brocard minimal
print('C min',C.min(),'marches avec C<=6',(C<=6).sum())
H=(q*q-p*p).astype(float); X=(p*p).astype(float)
u=np.log(X/H)/np.log(X)
for lo,hi in [(0,0.3),(0.3,0.36),(0.36,0.42),(0.42,1)]:
    s=(u>=lo)&(u<hi); print('u in',lo,hi,'n',s.sum(),'var Z',round(Z[s].var(),3),'u moyen',round(u[s].mean(),3),'Enew/null',round((Enew/(C*5/6))[s].mean(),3))
# partial correlation controlling u and gap
G=(q-p).astype(float)
Xm=np.column_stack([np.ones_like(u),u,np.log(G),np.log(X)])
def res(y): b=np.linalg.lstsq(Xm,y,rcond=None)[0]; return y-Xm@b
print('corr partielle Z2 vs Enew/C',corr(res(Z**2),res(Enew/C)))
print('corr partielle R_Z(1)',corr(res(Z)[:-1],res(Z)[1:]))
print('Q>=0 at',np.where(Q>=0)[0][:5], q[np.where(Q>=0)[0][:5]])

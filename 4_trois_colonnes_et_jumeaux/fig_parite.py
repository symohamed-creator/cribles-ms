# Le mur de parité, en image. Gauche : ce que le crible laisse passer. Droite : une lecture en colonnes
# donne le même total aux entiers à nombre pair et à nombre impair de facteurs premiers.
import numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#888','axes.linewidth':.6,'xtick.color':'#555','ytick.color':'#555','svg.fonttype':'none'})
X=10**7
lpf=np.zeros(X+1,np.int32); Om=np.zeros(X+1,np.int8)
for p in range(2,X+1):
    if lpf[p]==0:
        lpf[p::p]=np.where(lpf[p::p]==0,p,lpf[p::p])
        q=p
        while q<=X: Om[q::q]+=1; q*=p
    if p>3200 and lpf[p]==0: pass
V='#4b3fbf';O='#e8590c';G='#c9c9d6'
fig,ax=plt.subplots(1,2,figsize=(7.2,3.0))
a=ax[0]; us=[4,3,2.5,2]; lab=['∜x','∛x','x²⁄⁵','√x']
n=np.arange(X+1)
for i,u in enumerate(us):
    z=X**(1/u); s=(lpf>z)&(n>1); c1=int(((Om==1)&s).sum()); c2=int(((Om==2)&s).sum()); c3=int(((Om>=3)&s).sum())
    a.bar(i,c1,color=V,width=.62); a.bar(i,c2,bottom=c1,color=O,width=.62); a.bar(i,c3,bottom=c1+c2,color=G,width=.62)
    if c2: a.text(i,c1+c2/2,'%d %%'%round(100*c2/(c1+c2+c3)),ha='center',va='center',color='white',fontsize=7.5,fontweight='bold')
    print(u,c1,c2,c3)
a.set_xticks(range(4)); a.set_xticklabels(lab); a.set_xlabel('on raye les multiples des premiers jusqu\'à…  (x = 10⁷)'); a.set_ylabel('nombres restants')
a.set_title('Ce que le crible laisse passer',fontsize=8.5,loc='left',color='#222'); a.ticklabel_format(axis='y',style='plain'); a.set_yticks([0,500000,1000000]); a.set_yticklabels(['0','500 000','1 000 000'])
from matplotlib.patches import Patch
a.legend(handles=[Patch(fc=V,label='nombres premiers'),Patch(fc=O,label='produits de deux premiers'),Patch(fc=G,label='trois facteurs ou plus')],fontsize=7,frameon=False,loc='upper right')
# droite : lectures en colonnes
b=ax[1]; x=2*10**6; rng=np.random.default_rng(3); D=300
lam=np.where(Om[:x+1]%2==0,1,-1); lam[0]=0
pts=[]
def lecture(w):
    f=np.zeros(x+1)
    for d in range(1,D+1):
        if w[d]: f[d::d]+=w[d]
    f[0]=0; return f[lam==1].sum(),f[lam==-1].sum()
mu=np.zeros(D+1); mu[1]=1
for d in range(2,D+1):
    m=d;k=0;ok=True
    while m>1:
        p=lpf[m]; m//=p; k+=1
        if m%p==0: ok=False;break
    mu[d]=(-1)**k if ok else 0
sm=np.array([all(lpf[d//1]<=1 or True for _ in [0]) for d in range(D+1)])
named=[]
for z in (7,13,31):   # crible de Legendre tronqué : d | P(z), d <= D
    w=np.array([mu[d] if d>0 and all(p<=z for p in [lpf[d]] ) else 0 for d in range(D+1)],float)
    # d doit n'avoir que des facteurs <= z
    for d in range(2,D+1):
        m=d;big=False
        while m>1:
            p=lpf[m]
            if p>z: big=True
            m//=p
        if big: w[d]=0
    w[1]=1; named.append(lecture(w))
for _ in range(40):
    w=np.zeros(D+1); idx=rng.choice(np.arange(1,D+1),size=rng.integers(5,150),replace=False); w[idx]=rng.normal(size=len(idx)); w[1]=rng.normal()*3
    pts.append(lecture(w))
pts=np.array(pts); named=np.array(named); m=max(abs(pts).max(),abs(named).max())*1.08
b.plot([-m,m],[-m,m],color='#bbb',lw=.8,zorder=0)
b.plot(pts[:,0],pts[:,1],'o',ms=4,color=V,mec='white',mew=.4,label='40 lectures tirées au hasard')
b.plot(named[:,0],named[:,1],'D',ms=5,color=O,mec='white',mew=.5,label='cribles de Legendre (7, 13, 31)')
b.set_xlabel('total sur les entiers à nombre pair de facteurs'); b.set_ylabel('total sur les entiers à nombre impair')
b.set_title('Une lecture en colonnes ne voit pas la parité',fontsize=8.5,loc='left',color='#222'); b.grid(color='#eee',lw=.5); b.legend(fontsize=7,frameon=False,loc='upper left')
b.set_xticks([]); b.set_yticks([])
print('ecart relatif max',np.max(np.abs(pts[:,0]-pts[:,1])/np.maximum(1,np.abs(pts[:,0])+np.abs(pts[:,1]))), named)
fig.tight_layout(w_pad=2); fig.savefig('/home/claude/baby/pdfout/fig/parite.svg'); fig.savefig('/tmp/parite.png',dpi=120)

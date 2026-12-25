import numpy as np, math, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9.5,'svg.fonttype':'none'})
C=[1,7,11,13,17,19,23,29]; lab=[str(c) for c in C]
OUT='/home/claude/baby/pdfout/fig/'
def ann(ax,A,fmt,thr=None,col=None):
    for i in range(8):
        for j in range(8):
            if i==j: continue
            v=A[i,j]; ax.text(j,i,fmt(v),ha='center',va='center',fontsize=8.2,color=(col(v) if col else '#212529'))
def axes(ax,title):
    ax.set_xticks(range(8)); ax.set_xticklabels(lab); ax.set_yticks(range(8)); ax.set_yticklabels(lab)
    ax.set_title(title,fontsize=11.5,fontweight='bold',loc='left')
    for k in (0,5):
        for s in ('x','y'):
            pass
    for t in ax.get_xticklabels()+ax.get_yticklabels():
        if t.get_text() in ('1','19'): t.set_color('#c2255c'); t.set_fontweight('bold')
    ax.tick_params(length=0)
# ---------- Figure 9A : avances + transitions
L=np.loadtxt('lead.txt')*100; np.fill_diagonal(L,np.nan)
T=np.loadtxt('trans.txt'); T=T/T.sum(1,keepdims=True)*100
fig,ax=plt.subplots(1,2,figsize=(8.4,4.0))
cm=LinearSegmentedColormap.from_list('a',['#c2255c','#f8f9fa','#1c7ed6'])
im=ax[0].imshow(L,cmap=cm,vmin=0,vmax=100)
ann(ax[0],L,lambda v:f'{v:.0f}',col=lambda v:'white' if (v<12 or v>88) else '#212529')
axes(ax[0],'Qui mène la course ? (% du temps, jusqu\'à 2·10⁹)')
ax[0].set_xlabel('colonne b'); ax[0].set_ylabel('colonne a : en avance sur b')
cb=plt.colorbar(im,ax=ax[0],fraction=0.046,pad=0.03); cb.set_label('% du temps où a devance b')
cm2=LinearSegmentedColormap.from_list('b',['#f8f9fa','#ffe066','#f08c00','#c2255c'])
im2=ax[1].imshow(T,cmap=cm2,vmin=0,vmax=24)
for i in range(8):
    for j in range(8):
        ax[1].text(j,i,f'{T[i,j]:.1f}',ha='center',va='center',fontsize=8.2,color='white' if T[i,j]>17 else '#212529')
axes(ax[1],'Où tombe le premier suivant ? (%, jusqu\'à 2·10⁹)')
ax[1].set_xlabel('colonne du premier suivant'); ax[1].set_ylabel('colonne du premier')
cb=plt.colorbar(im2,ax=ax[1],fraction=0.046,pad=0.03); cb.set_label('% des successeurs (hasard : 12,5)')
plt.tight_layout(); plt.savefig(OUT+'p9_courses.svg'); plt.savefig('/tmp/f9a.png',dpi=80)
# ---------- Figure 10A : covariances mesurées / prévues + spectre
M=np.load('M.npy'); P=np.load('P.npy'); lnx=math.log(1.5e9)
Mo=M.copy(); np.fill_diagonal(Mo,np.nan); Pn=P.copy(); np.fill_diagonal(Pn,np.nan)
fig=plt.figure(figsize=(9.2,3.7)); gs=fig.add_gridspec(1,3,width_ratios=[1,1,0.9])
nm=TwoSlopeNorm(vmin=-0.03,vcenter=0,vmax=0.01)
cm3=LinearSegmentedColormap.from_list('c',['#5f3dc4','#d0bfff','#f8f9fa','#ffe8cc'])
for k,(A,t) in enumerate(((Mo,'Mesuré : 102 880 blocs vers 1,5·10⁹'),(Pn,'Prévu : − Λ(m) ÷ (φ(m) ln x)'))):
    a=fig.add_subplot(gs[k]); a.imshow(A*1000,cmap=cm3,norm=TwoSlopeNorm(vmin=-30,vcenter=0,vmax=10))
    for i in range(8):
        for j in range(8):
            if i!=j: a.text(j,i,f'{A[i,j]*1000:.0f}',ha='center',va='center',fontsize=8,color='white' if A[i,j]<-0.017 else '#343a40')
    axes(a,t); a.set_xlabel('covariance ÷ moyenne, en millièmes',fontsize=9.5)
b=fig.add_subplot(gs[2])
wm=np.sort(np.linalg.eigvalsh(-np.nan_to_num(Mo)*lnx))[::-1]; wp=np.sort(np.linalg.eigvalsh(-np.nan_to_num(Pn)*lnx))[::-1]
x=np.arange(8)
b.bar(x-0.2,wp,0.4,color='#d0bfff',label='prévu'); b.bar(x+0.2,wm,0.4,color='#5f3dc4',label='mesuré')
b.axhline(0,color='#adb5bd',lw=1); b.set_xticks([0,1,3,6]); b.set_xticklabels(['trivial','3','5','15'],fontsize=9)
b.set_title('Les modes propres (× ln x)',fontsize=11.5,fontweight='bold',loc='left'); b.legend(frameon=False,fontsize=9)
b.text(0,1.86,'1,756',ha='center',fontsize=8.5); b.text(1,0.75,'0,658',ha='center',fontsize=8.5); b.text(3,0.25,'0,147 ×3',ha='center',fontsize=8.5); b.text(6,-1.25,'−0,952 ×3',ha='center',fontsize=8.5); b.set_ylim(-1.4,2.0)
b.set_xlabel('caractère, par son conducteur',fontsize=9.5)
for s in ('top','right'): b.spines[s].set_visible(False)
plt.tight_layout(); plt.savefig(OUT+'p10_covariances.svg'); plt.savefig('/tmp/f10a.png',dpi=80)

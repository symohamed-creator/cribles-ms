import math, matplotlib, numpy as np
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9.5,'svg.fonttype':'path'})
G='#2b8a3e'; OR='#f08c00'; BL='#1c7ed6'; RO='#c2255c'; VI='#7048e8'
pc=np.loadtxt('premiers_course.txt')
def T(fn):
    return np.array([list(map(float,l.split()[1:])) for l in open(fn) if l.startswith('T')])
f1=T('f1.txt'); f3=T('f3.txt')
fig,ax=plt.subplots(figsize=(8.6,3.5))
X=pc[:,0]; d=(pc[:,1]-pc[:,2])/np.sqrt(pc[:,1]+pc[:,2])
ax.plot(X,d,color=RO,lw=1.4,label='les premiers eux-mêmes : rayon + moins rayon − (biais de Tchebychev)')
X1=f1[:,0]; d1=(f1[:,1]-f1[:,2])/np.sqrt(f1[:,1]+f1[:,2])
ax.plot(X1,d1,color=BL,lw=1.2,label='n² + n + 41 premier : n sur le rayon + moins n sur le rayon −')
X3=f3[:,0]*40; d3=(f3[:,3]-f3[:,4])/np.sqrt(f3[:,3]+f3[:,4])
ax.plot(X3,d3,color=VI,lw=1.2,label='n³ + 2 premier : valeur sur le rayon + moins valeur sur le rayon − (n ≤ X/40)')
ax.axhline(0,color='#adb5bd',lw=1)
ax.set_xscale('log'); ax.set_xlim(1e5,1e8)
ax.set_xlabel('X'); ax.set_ylabel('écart ÷ √(total)')
ax.set_title('Trois courses équitables : seule celle des premiers a un favori',fontsize=10.5,loc='left')
ax.legend(fontsize=8,loc='lower left',frameon=False)
for sp in ('top','right'): ax.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig('/home/claude/baby/pdfout/fig/p6_course_poly.svg',bbox_inches='tight'); fig.savefig('/home/claude/baby/dossier/p6coursepoly.svg',bbox_inches='tight')
print((d<0).mean(), (d1>0).mean(), (d3>0).mean(), d.min(), d[-1])

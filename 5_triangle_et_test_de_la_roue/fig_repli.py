# La ligne n du triangle de Pascal repliée sur une roue à 5 rayons : un premier (7) et un faux ami (9).
import numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from math import comb
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none'})
C=['#4b3fbf','#e8590c','#0f9d8a','#c2255c','#868e96']; r=5
fig,axs=plt.subplots(1,2,figsize=(7.4,4.2))
for ax,n,titre in zip(axs,[7,9],['Ligne 7 : un premier','Ligne 9 : un faux ami']):
    ax.set_xlim(-1.75,1.75); ax.set_ylim(-2.0,2.05); ax.set_aspect('equal'); ax.axis('off')
    ax.text(0,1.97,titre,ha='center',va='top',fontsize=10,fontweight='bold',color='#222')
    w=3.3/(n+1)
    for k in range(n+1):
        x=-1.65+k*w
        ax.add_patch(plt.Rectangle((x,1.38),w*.92,.3,fc=C[k%r],ec='none',alpha=.9))
        ax.text(x+w*.46,1.53,str(comb(n,k)),ha='center',va='center',color='white',fontsize=7.5,fontweight='bold')
        ax.text(x+w*.46,1.29,str(k),ha='center',va='top',color='#777',fontsize=6)
    ax.add_patch(plt.Circle((0,-.25),.95,fc='none',ec='#ddd',lw=1))
    f=[sum(comb(n,k) for k in range(n+1) if k%r==j) for j in range(r)]
    for j in range(r):
        a=np.pi/2-2*np.pi*j/r; x,y=np.cos(a),np.sin(a)-.25
        ax.plot([0,x*.95],[-.25,y+.25*0+(-.25)*0-0*(y)] if False else [-.25,-.25+np.sin(a)*.95],color=C[j],lw=2.2,solid_capstyle='round')
        v=f[j]%n
        ax.add_patch(plt.Circle((x*.95,-.25+np.sin(a)*.95),.2,fc=C[j] if v else 'white',ec=C[j],lw=1.6,zorder=3))
        ax.text(x*.95,-.25+np.sin(a)*.95,str(v),ha='center',va='center',fontsize=10,fontweight='bold',color='white' if v else C[j],zorder=4)
        ks=[k for k in range(n+1) if k%r==j]
        ax.text(x*1.42,-.25+np.sin(a)*1.36,' + '.join(str(comb(n,k)) for k in ks)+' = '+str(f[j]),ha='center',va='center',fontsize=6.6,color='#555')
    ax.text(0,-1.98,'restes modulo %d : '%n+'  '.join(str(x%n) for x in f)+('\ndeux cases : le rayon 0 et le rayon %d, la colonne de %d'%(n%r,n) if n==7 else '\nles rayons 1 et 3 ne s\'annulent pas : 9 est refusé'),ha='center',va='bottom',fontsize=7.6,color='#222',linespacing=1.5)
fig.subplots_adjust(left=.01,right=.99,top=.99,bottom=.01,wspace=.04)
fig.savefig('/home/claude/baby/pdfout/fig/repli.svg'); fig.savefig('/tmp/repli.png',dpi=110)

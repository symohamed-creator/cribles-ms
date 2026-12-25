import math, matplotlib, numpy as np
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9.5,'svg.fonttype':'path'})
G='#2b8a3e'; OR='#f08c00'; BL='#1c7ed6'; RO='#c2255c'
full=[l.split() for l in open('full.txt')]; q=[l.split() for l in open('quarts.txt')]
pts=[]  # (z,u,ratio_dens,ratio_V,err)
for z,u,dens,V,rd,rv in full:
    z=int(z)
    if z<3000: continue
    qs=[float(r[2]) for r in q if int(r[0])==z]; qv=[float(r[3]) for r in q if int(r[0])==z]
    pts.append((z,float(u),float(rd),float(rv),np.std(qs)/math.sqrt(len(qs)),np.std(qv)/math.sqrt(len(qv))))
for z,u,dens,V,rd,rv in [l.split() for l in open('full240.txt')]:
    if int(z)==1000: pts.append((1000,math.log(2e9)/math.log(1000),float(rd),float(rv),0.004,0.004))
pts.sort(key=lambda t:-t[1])
fig,ax=plt.subplots(figsize=(8.6,3.6))
u=[p[1] for p in pts]
ax.axhline(1,color='#adb5bd',lw=1)
ax.errorbar(u,[p[3] for p in pts],yerr=[2*p[5] for p in pts],fmt='s-',color=OR,ms=6,lw=1.2,capsize=2,label='normalisé par V(z), la densité du modèle local (Mertens)')
ax.errorbar(u,[p[2] for p in pts],yerr=[2*p[4] for p in pts],fmt='o-',color=BL,ms=6,lw=1.4,capsize=2,label='normalisé par δ(x, z), la densité réelle des survivants')
ax.axvspan(1.85,2.0,color='#d3f9d8',zorder=0); ax.text(1.93,0.935,'vrais\npremiers',ha='center',fontsize=8.5,color=G)
for p in pts: ax.text(p[1],1.017,f'z = {p[0]:,}'.replace(',',' '),ha='center',fontsize=7.5,color='#495057',rotation=0)
ax.set_xlim(3.25,1.85); ax.set_ylim(0.88,1.035)
ax.set_xlabel('u = ln x ÷ ln z   (x de 10⁹ à 5·10⁹ ; z = √x à droite)'); ax.set_ylabel('covariance mesurée ÷ prévue')
ax.set_title('La règle du gardien suit la densité réelle des survivants, du crible jusqu\'aux premiers',fontsize=10.5,loc='left')
ax.legend(fontsize=8.2,loc='lower left',frameon=False)
for sp in ('top','right'): ax.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig('/home/claude/baby/pdfout/fig/p10_densite.svg',bbox_inches='tight')
fig.savefig('/home/claude/baby/dossier/p10densite.svg',bbox_inches='tight')

import math, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':11,'svg.fonttype':'none'})
d=[l.split() for l in open('marches.txt')]
d=[(int(a),int(b),int(c),int(e),float(f)) for a,b,c,e,f in d]
fig,ax=plt.subplots(figsize=(11,3.6))
o=[(p,min(c,e)/E) for p,q,c,e,E in d if q-p>2]
t=[(p,min(c,e)/E) for p,q,c,e,E in d if q-p==2]
ax.scatter([a for a,b in o],[b for a,b in o],s=5,color='#adb5bd',label='autres marches',lw=0)
ax.scatter([a for a,b in t],[b for a,b in t],s=9,color='#2b8a3e',label='marches de jumeaux',lw=0)
# seuil : 2 premiers sur le rayon le plus pauvre, marche de jumeaux
P=[p for p,q,c,e,E in d if q-p==2]; S=[2/E for p,q,c,e,E in d if q-p==2]
ax.plot(P,S,color='#e8590c',lw=1.8,label='seuil 2 ÷ attendu (marche de jumeaux)')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(4,1.1e5); ax.set_ylim(2e-4,2)
ax.axhline(1,color='#495057',lw=1,ls=':')
ax.set_xlabel('gardien p (marche de p² à q²)'); ax.set_ylabel('rayon le plus pauvre ÷ attendu')
ax.set_title('Brocard sur les deux rayons : le rayon le plus pauvre de chaque marche, jusqu\'à $10^{10}$',fontsize=12,fontweight='bold',loc='left')
ax.annotate('p = 41 : 8 premiers sur 6k − 1\npour 11,3 attendus (0,71)',xy=(41,0.707),xytext=(150,0.09),fontsize=10,color='#343a40',arrowprops=dict(arrowstyle='->',color='#868e96'))
ax.text(1800,1.4e-2,'l\'écart au seuil se creuse comme p ÷ ln p',fontsize=10,color='#e8590c')
ax.legend(loc='lower left',fontsize=9,frameon=False)
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.grid(alpha=.25,which='major')
plt.tight_layout(); plt.savefig('/home/claude/baby/pdfout/fig/brocard_rayons.svg'); plt.savefig('/tmp/fd.png',dpi=90)

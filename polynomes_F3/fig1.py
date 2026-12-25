import matplotlib; matplotlib.use('agg')
import matplotlib.pyplot as plt, numpy as np
plt.rcParams['font.family']='DejaVu Sans'
I={4:18,5:48,6:116,7:312,8:810,9:2184,10:5880,11:16104,12:44220,13:122640}
C={4:[0,3,2,3],6:[12,14,16,14],8:[90,105,100,105],10:[720,732,744,732],12:[5460,5550,5520,5550]}
ns=list(range(5,14))
lab=['colonne carrée (1,1,1) : t = 0','t = 1 et t = 3 (égales)','t = 2']
col=['#c2255c','#1971c2','#2f9e44']
fig,ax=plt.subplots(1,2,figsize=(12.4,4.6),gridspec_kw={'width_ratios':[1.5,1]})
for j,t in enumerate([0,1,2]):
    y=[(C[n][t]-I[n]/8)/(I[n]/8)*100 if n in C else 0 for n in ns]
    ax[0].plot(ns,y,'-o',color=col[j],lw=2,ms=6,label=lab[j])
ax[0].axhline(0,color='#868e96',lw=.8)
for n in ns:
    if n%2: ax[0].axvspan(n-.35,n+.35,color='#f1f3f5',zorder=0)
ax[0].set_xticks(ns); ax[0].set_xlabel('degré n',fontsize=11); ax[0].set_ylabel('écart à la moyenne (%)',fontsize=11)
ax[0].set_title('Irréductibles de degré n par colonne de la roue x³ − x',fontsize=12)
ax[0].text(11.2,8.5,'degrés impairs (bandes grises) :\négalité exacte',ha='center',fontsize=9.5,color='#495057')
ax[0].legend(frameon=False,fontsize=9.5,loc='lower right')
for s in ('top','right'): ax[0].spines[s].set_visible(False)
# right: F2 cubes
n2=[9,12,15,18,21,24]; d2=[1,1,2,3,6,10]
ax[1].bar(range(len(n2)),d2,color='#7048e8',width=.6)
for i,v in enumerate(d2): ax[1].text(i,v+.25,str(v),ha='center',fontsize=10)
ax[1].set_xticks(range(len(n2))); ax[1].set_xticklabels([str(n) for n in n2])
ax[1].set_xlabel('degré n (multiple de 3)',fontsize=11)
ax[1].set_title('F₂[x], roue x² + x + 1 :\nirréductibles en moins dans la colonne 1',fontsize=12)
ax[1].set_yticks([]); [ax[1].spines[s].set_visible(False) for s in ('top','right','left')]
plt.tight_layout(); plt.savefig('note/fig/course.png',dpi=200)

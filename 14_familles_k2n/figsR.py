import math, json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Circle
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9.5,'svg.fonttype':'path'})
OUT='/home/claude/baby/dossier/'
G='#2b8a3e'; GR='#dee2e6'; OR='#f08c00'; VI='#7048e8'; BL='#1c7ed6'; RO='#c2255c'
# ---- R1 : la roue des exposants de 78557 (Z/36)
k=78557; S=[(3,2,0),(5,4,1),(7,3,1),(13,12,11),(19,18,15),(37,36,27),(73,9,3)]
cols={3:'#1c7ed6',5:'#2b8a3e',7:'#f08c00',13:'#7048e8',19:'#c2255c',37:'#0c8599',73:'#e8590c'}
fig,ax=plt.subplots(figsize=(9.2,4.1)); ax.set_xlim(0,10.6); ax.set_ylim(0,4.7); ax.axis('off'); ax.set_aspect('equal')
cx,cy,R=2.45,2.25,1.75
ax.add_patch(Circle((cx,cy),R,fill=False,ec='#ced4da',lw=1))
for n in range(36):
    a=math.pi/2-2*math.pi*n/36; x,y=cx+R*math.cos(a),cy+R*math.sin(a)
    q=[q for q,d,c in S if n%d==c][0]
    assert all((k*pow(2,n,qq)+1)%qq==0 for qq,d,c in S if n%d==c)
    ax.add_patch(Circle((x,y),0.15,fc=cols[q],ec='white',lw=1,zorder=3))
    ax.text(x,y,str(n),ha='center',va='center',fontsize=6.6,color='white',fontweight='bold',zorder=4)
ax.text(cx,cy+0.18,'78 557 · 2ⁿ + 1',ha='center',va='center',fontsize=11,fontweight='bold')
ax.text(cx,cy-0.22,'0 colonne ouverte\nsur 36',ha='center',va='center',fontsize=9.5,color=RO,fontweight='bold')
ax.text(0.1,4.55,"La roue des exposants de 78 557 : chaque n est fermé par un gardien",fontsize=11.5,fontweight='bold')
y0=3.75
ax.text(5.0,y0+0.35,'gardien q',fontsize=9,fontweight='bold'); ax.text(6.35,y0+0.35,'cycle du 2 (d)',fontsize=9,fontweight='bold'); ax.text(8.25,y0+0.35,'exposants fermés',fontsize=9,fontweight='bold')
for i,(q,d,c) in enumerate(S):
    y=y0-0.43*i
    ax.add_patch(Circle((5.12,y+0.05),0.12,fc=cols[q],ec='white'))
    ax.text(5.35,y,str(q),fontsize=9.5,va='bottom'); ax.text(6.75,y,str(d),fontsize=9.5,va='bottom')
    ax.text(8.25,y,f'n ≡ {c} (mod {d})',fontsize=9.5,va='bottom')
ax.text(5.0,0.45,"Le cycle de chaque gardien divise 36 : il suffit de regarder n modulo 36.\nCompté gardien par gardien (q < 10⁵), le produit des colonnes ouvertes vaudrait 1,04 ;\nle compte conjoint sur la roue de 36 vaut 0.",fontsize=8.8,color='#495057')
fig.savefig(OUT+'r1roue78557.svg',bbox_inches='tight'); plt.close(fig)
# ---- R2 : prévu / observé, et la place des candidats
res=json.load(open('ana.json'))
fig,(a1,a2)=plt.subplots(1,2,figsize=(9.6,3.7),gridspec_kw={'width_ratios':[1,1.25]})
for s,c,m,lab in (('+',BL,'o','k·2ⁿ + 1 (prouvés, test de Proth)'),('-',OR,'s','k·2ⁿ − 1 (probables)')):
    bins=res[s][4]
    a1.plot([b[1]/b[3] for b in bins],[b[2]/b[3] for b in bins],m,color=c,ms=(9 if s=='+' else 5),label=lab,mfc=(c if s=='-' else 'none'),mew=1.6)
mx=31; a1.plot([0,mx],[0,mx],color='#adb5bd',lw=1,zorder=0)
a1.set_xlim(0,mx); a1.set_ylim(0,mx); a1.set_xlabel('premiers prévus par k (moyenne du décile)'); a1.set_ylabel('premiers comptés par k')
a1.set_title('k impair < 8 000, n ≤ 1 500 : dix déciles de C',fontsize=9.5,loc='left'); a1.legend(fontsize=7.8,loc='upper left',frameon=False)
for sp in ('top','right'): a1.spines[sp].set_visible(False)
C=[float(l.split()[1]) for l in open('plus.txt')]
a2.hist(C,bins=60,range=(0,7),color='#a5d8ff',ec='white')
cand={21181:0.203,22699:0.081,24737:0.205,55459:0.260,67607:0.062}
for i,(kk,c) in enumerate(sorted(cand.items(),key=lambda t:t[1])):
    a2.axvline(c,color=RO,lw=1)
a2.annotate('les cinq candidats restants\ndu problème de Sierpiński :\nC entre 0,06 et 0,26',xy=(0.27,150),xytext=(4.3,150),color=RO,fontsize=8.5,arrowprops=dict(arrowstyle='->',color=RO,lw=0.9))
a2.axvline(2.0,color='#495057',lw=1,ls='--'); a2.text(3.2,195,'C moyen ≈ 2 (tirets)',fontsize=8.5,color='#495057')
a2.set_xlabel('constante C des colonnes ouvertes (famille k·2ⁿ + 1)'); a2.set_ylabel('nombre de k')
a2.set_title('Chaque doublement de n apporte en moyenne C premiers',fontsize=9.5,loc='left')
for sp in ('top','right'): a2.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig(OUT+'r2prevuobserve.svg',bbox_inches='tight'); plt.close(fig)

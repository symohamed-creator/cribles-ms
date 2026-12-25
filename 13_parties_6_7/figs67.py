import math, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Wedge
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9.5,'svg.fonttype':'path'})
OUT='/home/claude/baby/pdfout/fig/'
G='#2b8a3e'; GL='#b2f2bb'; GR='#dee2e6'; OR='#f08c00'; VI='#7048e8'; BL='#1c7ed6'; RO='#c2255c'
def wheel(ax,cx,cy,R,n,colors,labels=None,fs=8,r=None):
    r=r or min(0.42*R*math.sin(math.pi/n)*1.6,R*0.22)
    ax.add_patch(Circle((cx,cy),R,fill=False,ec='#ced4da',lw=1))
    pos={}
    for k in range(n):
        a=math.pi/2-2*math.pi*k/n; x,y=cx+R*math.cos(a),cy+R*math.sin(a); pos[k]=(x,y)
        ax.add_patch(Circle((x,y),r,fc=colors[k],ec='white',lw=1.2,zorder=3))
        ax.text(x,y,labels[k] if labels else str(k),ha='center',va='center',fontsize=fs,zorder=4,color='#212529')
    return pos
# ---------- F6a : les trois roues des jumeaux
def fam_fig(forms,name,title,fname,openres):
    fig,ax=plt.subplots(figsize=(9.2,3.2)); ax.set_xlim(0,10.6); ax.set_ylim(0.1,3.75); ax.axis('off'); ax.set_aspect('equal')
    xs=[0.95,2.75,4.85]; ps=[2,3,5]
    for x,p in zip(xs,ps):
        closed=[n for n in range(p) if any((a*n+b)%p==0 for a,b in forms)]
        cols=[GR if n in closed else GL for n in range(p)]
        wheel(ax,x,2.0,0.62 if p<5 else 0.8,p,cols,fs=9,r=0.2)
        ax.text(x,0.75,f'gardien {p}',ha='center',fontsize=9.5,fontweight='bold')
        ax.text(x,0.42,f'ferme {len(closed)}, garde {p-len(closed)}',ha='center',fontsize=9,color='#495057')
    ax.text(1.85,2.0,'×',ha='center',va='center',fontsize=16,color='#868e96'); ax.text(3.8,2.0,'×',ha='center',va='center',fontsize=16,color='#868e96')
    ax.text(6.05,2.0,'=',ha='center',va='center',fontsize=18,color='#868e96')
    live=[1,7,11,13,17,19,23,29]
    cols=[]; labs=[]
    for c in range(30):
        labs.append(str(c) if c in live else '')
        if c in openres: cols.append(G)
        elif c in live: cols.append(GR)
        else: cols.append('#f8f9fa')
    pos=wheel(ax,8.35,2.0,1.45,30,cols,labs,fs=7,r=0.17)
    for c in openres:
        x,y=pos[c]; ax.text(x,y,str(c),ha='center',va='center',fontsize=7.5,color='white',fontweight='bold',zorder=5)
    ax.text(8.35,2.0,f'{len(openres)} colonnes\nouvertes',ha='center',va='center',fontsize=10,fontweight='bold',color=G)
    ax.text(8.35,0.15,'MS-30 : 1 × 1 × 3 = 3',ha='center',fontsize=9.5,fontweight='bold')
    ax.text(0.1,3.62,title,fontsize=11.5,fontweight='bold')
    plt.savefig(OUT+fname,bbox_inches='tight'); plt.savefig('/tmp/'+fname.replace('.svg','.png'),dpi=80,bbox_inches='tight')
fam_fig([(1,0),(1,2)],'jumeaux','Les jumeaux n, n + 2 : chaque gardien ferme des restes, la roue multiplie les restes ouverts','f6_trois_roues.svg',[11,17,29])
# ---------- F6b : la loi des colonnes ouvertes, de roue en roue
fams={'jumeaux n, n+2':[(1,0),(1,2)],'Sophie Germain n, 2n+1':[(1,0),(2,1)],'sexy n, n+6':[(1,0),(1,6)],'triplet n, n+2, n+6':[(1,0),(1,2),(1,6)],'quadruplet n, n+2, n+6, n+8':[(1,0),(1,2),(1,6),(1,8)]}
primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]
lim={'jumeaux n, n+2':1.3203,'Sophie Germain n, 2n+1':1.3203,'sexy n, n+6':2.6406,'triplet n, n+2, n+6':2.8582,'quadruplet n, n+2, n+6, n+8':4.1511}
cl={'jumeaux n, n+2':G,'Sophie Germain n, 2n+1':BL,'sexy n, n+6':OR,'triplet n, n+2, n+6':VI,'quadruplet n, n+2, n+6, n+8':RO}
fig,ax=plt.subplots(figsize=(8.2,3.4))
names=['MS-6','MS-30','MS-210','MS-2 310','MS-30 030','','','','','','','','','','']
for f,forms in fams.items():
    k=len(forms); v=1.0; ys=[]
    for p in primes:
        nu=sum(1 for n in range(p) if any((a*n+b)%p==0 for a,b in forms))
        v*=(1-nu/p)/(1-1/p)**k; ys.append(v)
    ax.plot(range(1,len(primes)),ys[1:],'o-',ms=3.5,color=cl[f],label=f)
    ax.axhline(lim[f],color=cl[f],lw=0.8,ls=':')
    ax.text(len(primes)-0.6,lim[f]+(0.12 if f.startswith('triplet') else (-0.12 if f.startswith('sexy') else 0)),f'{lim[f]:.4f}'.replace('.',','),va='center',fontsize=8.5,color=cl[f])
ax.set_xticks(range(1,6)); ax.set_xticklabels(['MS-6','MS-30','MS-210','MS-2310','MS-30030'],fontsize=8)
ax.set_xlim(0.6,len(primes)+0.9); ax.set_ylabel('portes ouvertes ÷ portes d\'un tirage au hasard')
ax.set_title('Chaque famille a sa constante : la part des portes ouvertes se stabilise',fontsize=11.5,fontweight='bold',loc='left')
ax.text(10,0.4,'… puis 13, 17, … 47 : un gardien de plus à chaque pas',fontsize=8.5,color='#868e96',ha='center')
ax.legend(fontsize=8.5,frameon=False,loc='upper right',ncol=2,bbox_to_anchor=(1,1.02)); ax.set_ylim(0,7.2)
for s in ('top','right'): ax.spines[s].set_visible(False)
plt.tight_layout(); plt.savefig(OUT+'f6_constantes.svg'); plt.savefig('/tmp/f6_constantes.png',dpi=80)
# ---------- F7a : Goldbach sur la roue MS-30
live=[1,7,11,13,17,19,23,29]
fig,axs=plt.subplots(1,3,figsize=(9.6,3.6))
for ax,(M,lab) in zip(axs,((30,'M multiple de 30'),(36,'M ≡ 6 (mod 30)'),(32,'M ≡ 2 (mod 30)'))):
    ax.set_xlim(-1.6,1.6); ax.set_ylim(-1.75,1.55); ax.axis('off'); ax.set_aspect('equal')
    cols=['#f8f9fa' if c not in live else GL for c in range(30)]
    pos=wheel(ax,0,0,1.2,30,cols,[str(c) if c in live else '' for c in range(30)],fs=7,r=0.13)
    pairs=[(a,(M-a)%30) for a in live if (M-a)%30 in live]
    for a,b in pairs:
        (x1,y1),(x2,y2)=pos[a],pos[b]
        if a==b: ax.add_patch(Circle((x1*1.12,y1*1.12),0.09,fill=False,ec=OR,lw=1.6))
        elif a<b: ax.plot([x1*0.9,x2*0.9],[y1*0.9,y2*0.9],color=OR,lw=2.2,zorder=6,solid_capstyle='round')
    n=len(pairs)
    ax.set_title(f'{lab} : {n} paires',fontsize=10.5,fontweight='bold')
    fac={30:'2 × 4 = 8',36:'2 × 3 = 6',32:'1 × 3 = 3'}[M]
    ax.text(0,-1.6,f'restes ouverts aux gardiens 3 et 5 : {fac}',ha='center',fontsize=9,color='#495057')
plt.suptitle('Goldbach colonne par colonne : les paires (a, M − a) de colonnes vivantes',fontsize=10.5,fontweight='bold',x=0.02,ha='left')
plt.tight_layout(); plt.savefig(OUT+'f7_goldbach_roue.svg'); plt.savefig('/tmp/f7_goldbach_roue.png',dpi=80)

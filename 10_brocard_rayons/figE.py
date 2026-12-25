import math, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':11,'svg.fonttype':'none'})
def isp(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
s3=math.sqrt(3)/2
def pts(lo,hi,R):
    out=[]
    for a in range(-R,R+1):
        for b in range(-R,R+1):
            N=a*a-a*b+b*b
            if lo<N<hi: out.append((a-b/2,b*s3,N))
    return out
p,q=41,43
fig,ax=plt.subplots(1,2,figsize=(11,5.4))
A=ax[0]; P=pts(p*p,q*q,50)
for r,c in ((p,'#adb5bd'),(q,'#adb5bd')): A.add_patch(plt.Circle((0,0),r,fill=False,color=c,lw=1))
A.add_patch(plt.Circle((0,0),q,color='#f1f3f5',zorder=0)); A.add_patch(plt.Circle((0,0),p,color='white',zorder=0))
pr=[(x,y) for x,y,N in P if isp(N)]; co=[(x,y) for x,y,N in P if not isp(N) and N%6==1]; ot=[(x,y) for x,y,N in P if N%6!=1]
A.scatter([x for x,y in ot],[y for x,y in ot],s=5,color='#ced4da',zorder=2,label=f'multiple de 3 ou de 4 ({len(ot)} points)')
A.scatter([x for x,y in co],[y for x,y in co],s=14,color='#f08c00',zorder=3,label=f'faux ami du rayon + ({len(co)} points)')
A.scatter([x for x,y in pr],[y for x,y in pr],s=16,color='#2b8a3e',zorder=4,label=f'premier d\'Eisenstein ({len(pr)} points = 12 × 12)')
A.set_aspect('equal'); A.set_xlim(-46,46); A.set_ylim(-46,46); A.axis('off')
A.set_title('La marche 41² → 43² dans le plan d\'Eisenstein',fontsize=12,fontweight='bold')
A.legend(loc='lower center',bbox_to_anchor=(0.5,-0.13),fontsize=9,frameon=False)
A.text(0,0,'rayon + :\n12 premiers\n= 144 points\n\nrayon − :\naucun point,\nni premier\nni faux ami',ha='center',va='center',fontsize=10,color='#495057')
B=ax[1]
cols={7:'#1c7ed6',13:'#7048e8',19:'#c2255c',37:'#e8590c'}
for u,c in cols.items():
    r1,r2=p/math.sqrt(u),q/math.sqrt(u)
    B.add_patch(plt.Circle((0,0),r2,color=c,alpha=.13,zorder=0)); B.add_patch(plt.Circle((0,0),r1,color='white',zorder=0))
    Q=pts(p*p/u,q*q/u,20)
    B.scatter([x for x,y,N in Q],[y for x,y,N in Q],s=18,color=c,zorder=3,label=f'u = {u} : rayon {r1:.1f}, largeur {2/math.sqrt(u):.2f}, {len(Q)} points')
# réseau en fond
g=[(a-b/2,b*s3) for a in range(-20,21) for b in range(-20,21) if (a-b/2)**2+(b*s3)**2<18**2]
B.scatter([x for x,y in g],[y for x,y in g],s=2,color='#ced4da',zorder=1)
B.set_aspect('equal'); B.set_xlim(-17.5,17.5); B.set_ylim(-17.5,17.5); B.axis('off')
B.set_title('Un facteur de norme u : la marche devient un anneau\nde largeur 2/√u, plus fin que le réseau',fontsize=12,fontweight='bold')
B.legend(loc='lower center',bbox_to_anchor=(0.5,-0.2),fontsize=9,frameon=False)
plt.tight_layout(); plt.savefig('/home/claude/baby/pdfout/fig/eisenstein_marche.svg'); plt.savefig('/tmp/fe.png',dpi=80)
print(len(pr),len(co))

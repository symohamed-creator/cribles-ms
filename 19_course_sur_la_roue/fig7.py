import math, json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9.5,'svg.fonttype':'path'})
G='#2b8a3e'; GL='#b2f2bb'; GR='#dee2e6'; OR='#f08c00'; OL='#ffe8cc'; RO='#c2255c'; INK='#212529'
D=json.load(open('course.json'))
fig,ax=plt.subplots(figsize=(10.4,4.0)); ax.set_xlim(0,13.2); ax.set_ylim(-0.9,5.0); ax.axis('off'); ax.set_aspect('equal')
def pos(cx,cy,R,k): a=math.pi/2-2*math.pi*k/6; return cx+R*math.cos(a), cy+R*math.sin(a)
def wheel(cx,cy,R,r,lab=True,fs=9):
    ax.add_patch(Circle((cx,cy),R,fill=False,ec='#ced4da',lw=1))
    for k in range(6):
        x,y=pos(cx,cy,R,k)
        fc= GL if k==1 else (OL if k==5 else '#f1f3f5'); ec= G if k==1 else (OR if k==5 else '#dee2e6')
        ax.add_patch(Circle((x,y),r,fc=fc,ec=ec,lw=1.4,zorder=3))
        if lab: ax.text(x,y,str(k),ha='center',va='center',fontsize=fs,zorder=4,color=INK if k in (1,5) else '#adb5bd')
# --- panneau gauche : les carres tombent tous sur le rayon +
cx,cy,R=2.15,2.35,1.55
wheel(cx,cy,R,0.27)
ax.text(cx,4.75,'Les carrés vont tous sur le rayon +',ha='center',fontsize=11,fontweight='bold')
p1=pos(cx,cy,R,1); p5=pos(cx,cy,R,5)
ax.text(p1[0]+0.42,p1[1]+0.2,'6k + 1\nrayon +',fontsize=8.5,color=G,fontweight='bold')
ax.text(p5[0]-1.15,p5[1]+0.2,'6k − 1\nrayon −',fontsize=8.5,color=OR,fontweight='bold')
arr=dict(arrowstyle='->',lw=1.5,mutation_scale=13)
ax.add_patch(FancyArrowPatch((p5[0]+0.2,p5[1]+0.2),(p1[0]-0.2,p1[1]+0.2),connectionstyle='arc3,rad=-0.42',color=OR,**arr))
ax.text(cx,cy-0.02,'− × − = +',ha='center',fontsize=10,color=OR,fontweight='bold')
ax.text(cx,cy-0.38,'+ × + = +',ha='center',fontsize=10,color=G,fontweight='bold')
ax.text(cx,cy-0.78,'5², 7², 11², 13² …',ha='center',fontsize=8,color='#495057')
ax.text(cx,-0.45,'Les carrés de premiers\nsont retirés du rayon + :\nle rayon − prend l\'avance.',ha='center',fontsize=8.6,color='#495057')
# --- panneau droit : une roue par hauteur, l'aiguille pointe vers le meneur
ax.text(8.9,4.75,'La course, roue par roue : l\'aiguille montre le meneur',ha='center',fontsize=11,fontweight='bold')
xs=[5.35,7.0,8.65,10.3,11.95]; ex=[4,5,6,7,8]
xs=[4.95,6.55,8.15,9.75,11.35,12.95-0.0]
ex=[3,4,5,6,7,8]
xs=[5.05,6.45,7.85,9.25,10.65,12.05]
for x0,e in zip(xs,ex):
    d=D[str(e)]; R2=0.6; cy2=2.75
    wheel(x0,cy2,R2,0.13,lab=False)
    q1=pos(x0,cy2,R2,1); q5=pos(x0,cy2,R2,5)
    L=min(d['norm'],1.4)/1.4*R2*0.95
    ang=math.atan2(q5[1]-cy2,q5[0]-x0)
    ax.add_patch(FancyArrowPatch((x0,cy2),(x0+L*math.cos(ang),cy2+L*math.sin(ang)),arrowstyle='-|>',mutation_scale=10,lw=2,color=RO,zorder=5))
    ax.add_patch(Circle((x0,cy2),0.04,fc=RO,ec=RO,zorder=6))
    ax.text(x0,cy2+R2+0.32,f'x = 10{"⁰¹²³⁴⁵⁶⁷⁸⁹"[e]}',ha='center',fontsize=9,fontweight='bold')
    ax.text(x0,cy2-R2-0.33,f'+{d["lead"]}',ha='center',fontsize=8.4,color=OR)
    ax.text(x0,cy2-R2-0.65,f'{d["sq"]}',ha='center',fontsize=8.2,color=G)
    ax.text(x0,cy2-R2-0.97,f'{d["norm"]:.2f}'.replace('.',','),ha='center',fontsize=8.2,color=RO)
ax.text(9.15,-0.1,'Sous chaque roue : avance du rayon − (orange), carrés de premiers déjà passés (vert),\nlongueur de l\'aiguille, l\'avance divisée par √x ÷ ln x (rose) : elle tourne autour de 1, la part des carrés.\nLe rayon + ne passe devant qu\'à 608 981 813 029 (Bays et Hudson), puis une infinité de fois (Littlewood).',ha='center',fontsize=7.9,color='#495057')
fig.savefig('/home/claude/baby/pdfout/fig/course_rayons_roue.svg',bbox_inches='tight')

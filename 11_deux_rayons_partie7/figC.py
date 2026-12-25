import math, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':11,'svg.fonttype':'none'})
d=[tuple(map(int,l.split())) for l in open('course.txt')]
x=[n for n,a,b in d]; diff=[b-a for n,a,b in d]
xn=[n for n,a,b in d if n>=1000]; norm=[(b-a)*math.log(n)/math.sqrt(n) for n,a,b in d if n>=1000]
fig,ax=plt.subplots(1,2,figsize=(11,3.9))
a=ax[0]; a.fill_between(x,diff,color='#d0bfff',alpha=.7,step='post'); a.plot(x,diff,color='#7048e8',lw=1.4,drawstyle='steps-post')
a.set_xscale('log'); a.axhline(0,color='#adb5bd',lw=1); a.set_xlim(10,1e8)
a.set_title('La course des deux rayons : rayon − moins rayon +',fontsize=12,fontweight='bold',loc='left')
a.set_xlabel('hauteur x'); a.set_ylabel('π(x ; 6, 5) − π(x ; 6, 1)')
a.text(15,700,'Le rayon − mène partout sous 10⁸ ;\nle rayon + ne passe devant\nqu\'à 608 981 813 029.',fontsize=10,color='#495057',va='top')
b=ax[1]; b.plot(xn,norm,color='#1c7ed6',lw=1.2); b.axhline(1,color='#e8590c',lw=1.6,ls='--')
b.axhline(0,color='#adb5bd',lw=1)
b.set_xscale('log'); b.set_xlim(1e3,1e8)
b.set_title('Ramenée à √x ÷ ln x, elle oscille autour de 1',fontsize=12,fontweight='bold',loc='left')
b.set_xlabel('hauteur x'); b.set_ylabel('écart × ln x ÷ √x')
b.set_ylim(-0.45,2.3); b.text(1.15e3,-0.38,'ligne 1 = la part des carrés, tous sur le rayon +',fontsize=10,color='#e8590c',va='bottom')
for z in ax:
    z.spines['top'].set_visible(False); z.spines['right'].set_visible(False); z.grid(alpha=.25)
plt.tight_layout()
plt.savefig('/home/claude/baby/pdfout/fig/course_rayons.svg')
plt.savefig('/tmp/fc.png',dpi=90)

import numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#888','axes.linewidth':.6,'xtick.color':'#555','ytick.color':'#555','svg.fonttype':'none'})
V='#4b3fbf';R='#c2185b';G='#999';O='#e8590c'
OUT='/home/claude/baby/pdfout/fig/'
def save(f,n): f.savefig(OUT+n+'.svg'); f.savefig('/tmp/'+n+'.png',dpi=130)
# --- 1. chaînes de Cunningham et cycle du 2
fig,ax=plt.subplots(1,3,figsize=(7.2,1.95),gridspec_kw={'width_ratios':[1,1,1.25]})
for a,q in zip(ax[:2],(5,7)):
    th=lambda k: np.pi/2-2*np.pi*k/q
    a.add_patch(plt.Circle((0,0),1,fill=False,color='#ddd',lw=1))
    cyc=[]; x=1; inv2=pow(2,-1,q)
    while x not in cyc: cyc.append(x); x=x*inv2%q
    for k in range(q):
        c=V if k in cyc else '#ccc'
        a.plot(np.cos(th(k)),np.sin(th(k)),'o',ms=15 if k in cyc else 11,color=c,mec='white',mew=1,zorder=3)
        a.text(np.cos(th(k)),np.sin(th(k)),str(k),ha='center',va='center',color='white' if k in cyc else '#555',fontsize=9,zorder=4)
    for i,(u,v) in enumerate(zip(cyc,cyc[1:]+cyc[:1])):
        a.annotate('',xy=(.8*np.cos(th(v)),.8*np.sin(th(v))),xytext=(.8*np.cos(th(u)),.8*np.sin(th(u))),arrowprops=dict(arrowstyle='->',color=R,lw=1.1,shrinkA=6,shrinkB=6,connectionstyle='arc3,rad=.25'))
    for i,u in enumerate(cyc): a.text(1.62*np.cos(th(u)),1.5*np.sin(th(u))+(-.12 if np.sin(th(u))<-.3 else .1),f'maillon {i}',ha='center',va='center',fontsize=8.5,color=R)
    a.set_title(f'gardien {q} : cycle de {len(cyc)}',fontsize=10,loc='left',color='#222')
    a.set_xlim(-1.9,1.9); a.set_ylim(-1.65,1.6); a.set_aspect('equal'); a.axis('off')
b=ax[2]; L=np.arange(1,9)
for q,c in ((5,V),(7,R),(11,O)):
    o=1; x=2
    while x!=1: x=x*2%q; o+=1
    b.plot(L,np.minimum(L,o),'o-',ms=3.5,color=c,lw=1.2,mec='white',mew=.4); b.text(8.2,min(8,o),f'{q}',color=c,va='center',fontsize=9)
b.set_xlabel('nombre ℓ de maillons',fontsize=9.5); b.set_ylabel('restes fermés',fontsize=9.5); b.tick_params(labelsize=8.5); b.set_title('restes fermés = min(ℓ, cycle)',fontsize=10,loc='left',color='#222')
b.grid(color='#eee',lw=.5); b.set_xticks(L); b.set_xlim(.5,8.9)
fig.tight_layout(w_pad=1); save(fig,'chaines_cycle')
# --- 2. coût du test de la roue face à AKS
fig,a=plt.subplots(figsize=(7.2,2.5))
nb=['2³² − 5  (roue 13)','2⁶¹ − 1  (roue 17)','2¹²⁷ − 1  (roue 5)']; ro=[2.6e3,8.4e3,1.5e3]; ak=[6.9e10,6.3e12,1.1e15]; rap=['3·10⁷','8·10⁸','7·10¹¹']
y=np.arange(3)[::-1]
a.barh(y+.18,ro,.34,color=V,label='test de la roue'); a.barh(y-.18,ak,.34,color='#c9c4ee',label='AKS')
for i in range(3):
    a.text(ro[i]*1.4,y[i]+.18,['2,6·10³','8,4·10³','1,5·10³'][i],va='center',fontsize=7,color=V)
    a.text(ak[i]*1.4,y[i]-.18,f'× {rap[i]}',va='center',fontsize=7,color='#555')
a.set_xscale('log'); a.set_yticks(y); a.set_yticklabels(nb); a.set_xlim(1e2,1e19)
a.set_xlabel('multiplications modulo n (échelle logarithmique)'); a.legend(frameon=False,fontsize=7,loc='lower left',bbox_to_anchor=(.55,1.0),ncol=2); a.grid(axis='x',color='#eee',lw=.5)
for t in a.get_xticklabels(): pass
fig.tight_layout(); save(fig,'cout_roue')
# --- 3. loi de Legendre : casiers, test à l'aveugle, facteur d'un gardien
fig,ax=plt.subplots(1,2,figsize=(7.2,2.6))
a=ax[0]; lab=['aucun\n(5, 29, 53)','2 seul\n(17, 41, 89)','3 seul\n(13, 37, 61)','les deux\n(73)']; val=[.29,.33,1.01,1.35]
a.bar(range(4),val,.6,color='#c9c4ee',edgecolor=V,lw=.8)
for i,v in enumerate(val): a.text(i,v+.04,f'{v:.2f}'.replace('.',','),ha='center',fontsize=7,color=V)
bl=[(1,.27,.33,'101'),(0,.36,.34,'113'),(2,1.04,1.08,'109'),(3,1.39,1.42,'97')]
for i,p,c,n in bl:
    a.plot(i+.38,p,'_',ms=11,mew=1.6,color='#222'); a.plot(i+.38,c,'o',ms=4,color=R,mec='white',mew=.4); a.text(i+.47,c,n,fontsize=6.5,color=R,va='center')
a.set_xticks(range(4)); a.set_xticklabels(lab,fontsize=6.8); a.set_ylim(0,1.65)
a.set_ylabel(r'$A_q$ en unités de $L(1,\psi)\,/\,q^{3/2}$'); a.set_title('Les quatre casiers : 2 et 3 sont-ils des carrés ?',fontsize=8,loc='left',color='#222')
a.text(-.4,1.55,'trait : prédit à l’aveugle ;  point : calculé',fontsize=6.8,color='#555')
b=ax[1]; pp=np.linspace(4.2,48,200); b.plot(pp,(pp-3)/(pp-1),color=G,lw=1)
P=[5,7,13,43]; F=[.28,.55,.79,.94]
b.plot(P,F,'o',ms=5,color=V,mec='white',mew=.5)
for p,f in zip(P,F): b.text(p+1,f-.06,str(p),fontsize=7,color=V)
b.annotate('p = 7 : 0,52 → 0,55\nquand les blocs s’allongent',xy=(7,.55),xytext=(15,.36),fontsize=6.8,color='#555',arrowprops=dict(arrowstyle='->',color='#aaa',lw=.7))
b.text(30,.80,'(p − 3)/(p − 1)',color=G,fontsize=7.5)
b.set_xlabel('gardien ajouté p, non carré modulo q'); b.set_ylabel('facteur sur l’amplitude (valeur absolue)')
b.set_title('Ajouter un gardien qui n’est pas un carré',fontsize=8,loc='left',color='#222'); b.grid(color='#eee',lw=.5); b.set_ylim(0,1.05)
fig.tight_layout(w_pad=2); save(fig,'legendre_casiers')
# --- 4. F_q[t] : l'amplitude erre, la loi se précise
fig,ax=plt.subplots(1,2,figsize=(7.2,2.3))
h3=np.arange(3,12); A3=[1.048,1.63,1.359,.654,.18,.866,.49,.76,.520]; v3=[2.5,56.9,55.9,20.9,3.9,88,87.5,99.3,99.7]
h5=np.arange(3,8); A5=[1.634,.548,1.006,.458,.778]; v5=[16.3,8.2,64.1,51.7,93]
a=ax[0]; a.plot(h3,A3,'o-',color=V,ms=3.5,lw=1.2,mec='white',mew=.4,label='q = 3'); a.plot(h5,A5,'o-',color=R,ms=3.5,lw=1.2,mec='white',mew=.4,label='q = 5')
a.set_xlabel('degré h de l’intervalle'); a.set_ylabel(r'$A\cdot|P|^{3/2}$'); a.plot([7.5,11],[.63,.63],ls='--',color=G,lw=.8); a.text(11.1,.63,'0,63 ?',color=G,fontsize=7,va='center'); a.set_title('L’amplitude oscille, de moins en moins',fontsize=8,loc='left',color='#222'); a.legend(frameon=False,fontsize=7); a.grid(color='#eee',lw=.5); a.set_ylim(0,1.8)
b=ax[1]; b.bar(h3-.2,v3,.38,color=V); b.bar(h5+.2,v5,.38,color=R)
b.set_xlabel('degré h de l’intervalle'); b.set_ylabel('variance expliquée par J (%)'); b.set_title('mais la loi en J se précise',fontsize=8,loc='left',color='#222'); b.set_ylim(0,105); b.grid(axis='y',color='#eee',lw=.5)
fig.tight_layout(w_pad=2); save(fig,'fq_amplitude')
# --- 5. la roue choisie, pour tous les impairs sous 2^32
d=[l.split() for l in open('/home/claude/baby/figs2/rdist.txt')]
r=[int(x[0]) for x in d]; c=[int(x[1]) for x in d]; f=[float(x[2]) for x in d]
fig,a=plt.subplots(figsize=(7.2,2.25))
a.bar(range(len(r)),f,.65,color=V); a.set_yscale('log'); a.set_xticks(range(len(r))); a.set_xticklabels([str(x) for x in r])
for i,(ff,cc) in enumerate(zip(f,c)):
    t=f'{ff*100:.0f} %'.replace('.',',') if ff>.01 else f'{cc:,}'.replace(',',' ')
    a.text(i,ff*1.6,t,ha='center',fontsize=6.5,color='#555')
a.set_xlabel('roue r choisie par le test'); a.set_ylabel('part des n'); a.set_ylim(1e-9,4); a.grid(axis='y',color='#eee',lw=.5)
a.set_title('Les 2,1 milliards d’impairs sous 2³² : la roue a 5 rayons pour 40 % d’entre eux, jamais plus de 43',fontsize=8,loc='left',color='#222')
fig.tight_layout(); save(fig,'roue_r')

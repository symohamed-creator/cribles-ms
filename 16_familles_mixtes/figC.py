import matplotlib, numpy as np
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9.5,'svg.fonttype':'path'})
OR='#f08c00'; BL='#1c7ed6'; GR='#adb5bd'; G='#2b8a3e'
def rd(f): return [(float(l.split()[0][2:]),float(l.split()[-1])) for l in open(f)]
c=rd('kqc.txt'); w=rd('kqw.txt')
fig,(a1,a2)=plt.subplots(1,2,figsize=(9.4,3.5),gridspec_kw={'width_ratios':[1.15,1]})
a1.plot([x for x,_ in c],[y for _,y in c],'o-',color=BL,label='Cullen  n·2ⁿ + 1')
a1.plot([x for x,_ in w],[y for _,y in w],'s-',color=OR,label='Woodall  n·2ⁿ − 1')
a1.axhline(1,color=GR,lw=1); a1.axvspan(1000,15000,color='#fff3bf',zorder=0); a1.text(3900,0.06,'q de n à 5n',ha='center',fontsize=8.3)
a1.set_xscale('log'); a1.set_ylim(0,1.1); a1.set_xlabel('gardiens q ≤ Q  (n entre 1 000 et 3 000)'); a1.set_ylabel('survivants ÷ hasard')
a1.set_title('Les survivants tombent quand q atteint n, puis se stabilisent',fontsize=9.5,loc='left'); a1.legend(fontsize=8,frameon=False,loc='center right')
lab=['Cullen','Woodall']; naive=[19.7,19.7]; corr=[7.5,15.5]; obs=[9,18]
x=np.arange(2); wd=0.26
a2.bar(x-wd,naive,wd,color=GR,label='prévu, constante naïve C = 2')
a2.bar(x,corr,wd,color=G,label='prévu, gardiens jusqu\'à 2·10⁶')
a2.bar(x+wd,obs,wd,color='#212529',label='premiers connus (OEIS)')
for i in range(2):
    for dx,v in ((-wd,naive[i]),(0,corr[i]),(wd,obs[i])): a2.text(i+dx,v+0.4,f'{v:g}'.replace('.',','),ha='center',fontsize=8.5)
a2.set_xticks(x); a2.set_xticklabels(lab); a2.set_ylim(0,30); a2.set_ylabel('premiers pour 100 ≤ n < 10⁵')
a2.set_title('Avec les grands gardiens, la prévision tombe juste',fontsize=9.5,loc='left'); a2.legend(fontsize=7.8,frameon=False,loc='upper left')
for a in (a1,a2):
    for sp in ('top','right'): a.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig('/home/claude/baby/pdfout/fig/p6_cullen.svg',bbox_inches='tight'); fig.savefig('/home/claude/baby/dossier/p6cullen.svg',bbox_inches='tight')

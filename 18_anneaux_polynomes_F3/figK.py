import json, math, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9.2,'svg.fonttype':'path'})
BL='#1c7ed6'; OR='#f08c00'; G='#2b8a3e'; RO='#c2255c'; GR='#868e96'
R=json.load(open('res3.json')); rc=json.load(open('race.json'))
ns=sorted(int(k) for k in R)
fig,ax=plt.subplots(1,3,figsize=(11.2,3.5),gridspec_kw={'width_ratios':[1,1,1.05]})
a=ax[0]
for key,col,lab in (('T1',BL,'cousines par un gardien de degré 1'),('T2',OR,'cousines par T² + 1 (degré 2)'),('M',GR,'deux gardiens ou plus')):
    y=[R[str(n)]['out'][key][0]*n for n in ns]; e=[2*R[str(n)]['out'][key][3]*n for n in ns]
    p=[R[str(n)]['out'][key][1]*n for n in ns]; f1=[R[str(n)]['out'][key][2]*n for n in ns]
    a.errorbar(ns,y,yerr=e,fmt='o',color=col,ms=5,capsize=2,label=lab)
    a.plot(ns,p,'-',color=col,lw=1.2); a.plot(ns,f1,':',color=col,lw=1)
a.set_xlabel('degré n'); a.set_ylabel('n × covariance ÷ moyenne'); a.set_ylim(-0.62,0.08)
a.set_title('La règle du gardien dans F₃[T]',fontsize=10,loc='left')
a.text(13,-0.585,'trait plein : Hardy–Littlewood exact ; pointillé : − deg P ÷ (|P| − 1)',fontsize=7.2,color='#495057')
a.legend(fontsize=7.2,frameon=False,loc='upper right',bbox_to_anchor=(1,0.86))
a=ax[1]; c=R['17']['chars']; D=R['17']['D']
deg=np.array([x[0] for x in c]); lam=np.array([x[1] for x in c])-D; lp=np.array([x[2] for x in c])
jit=(np.arange(len(deg))%7-3)*0.03
a.plot(deg+jit,lam*17,'o',color=BL,ms=4,alpha=0.75,label='mesuré, 64 caractères')
dd=np.arange(0,6); a.plot(dd,[np.mean(lp[deg==d])*17 for d in dd],'s',color=RO,ms=7,mfc='none',mew=1.5,label='Hardy–Littlewood exact')
a.plot(dd,dd-3.25,'-',color=G,lw=1.2,label='deg cond χ − 3,25')
a.set_xlabel('degré du conducteur de χ'); a.set_ylabel('n × valeur propre (hors diagonale)')
a.set_title('Le spectre suit le degré du conducteur (n = 17)',fontsize=10,loc='left'); a.legend(fontsize=7.4,frameon=False,loc='upper left')
a=ax[2]; N=np.arange(3,18); meas=[rc['meas'][str(n)] for n in N]
osc=[-2*3**(n/2)*math.cos(n*math.pi/6) for n in N]
a.bar(N,[n*m/3**(n/2) for n,m in zip(N,meas)],color='#a5d8ff',label='n·Δ(n) ÷ √3ⁿ, compté')
a.plot(N,[o/3**(n/2) for n,o in zip(N,osc)],'o-',color=RO,ms=4,lw=1,label='part des deux zéros : −2 cos(nπ/6)')
a.axhline(0,color=GR,lw=0.8)
a.set_xticks(range(3,18,2)); a.set_xlabel('degré n'); a.set_title('La course des deux rayons modulo T³ − T + 1',fontsize=10,loc='left'); a.legend(fontsize=7.4,frameon=False,loc='lower left')
for x in ax:
    for sp in ('top','right'): x.spines[sp].set_visible(False)
fig.tight_layout(); fig.savefig('/home/claude/baby/dossier/p10ff3.svg',bbox_inches='tight'); fig.savefig('/home/claude/baby/pdfout/fig/p10_ff3.svg',bbox_inches='tight')
for d in range(6): print(d, np.round(lam[deg==d]*17,3))

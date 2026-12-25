import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, math
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none'})
V=[a for a in range(1,30) if math.gcd(a,30)==1]
B='#5f3dc4'; O='#e8590c'; G='#adb5bd'
fig,ax=plt.subplots(1,4,figsize=(10,2.9))
for a_,n in zip(ax,[1,6,15,30]):
    z=[np.exp(2j*np.pi*a*n/30) for a in V]; S=sum(z); assert abs(S.imag)<1e-9
    a_.add_patch(plt.Circle((0,0),1,fill=False,color=G,lw=0.8))
    a_.annotate('',xy=(S.real/8,0),xytext=(0,0),arrowprops=dict(arrowstyle='-|>',color=O,lw=4,mutation_scale=16,alpha=.85),zorder=1)
    dirs={}
    for w in z: dirs.setdefault((round(w.real,6),round(w.imag,6)),0); dirs[(round(w.real,6),round(w.imag,6))]+=1
    for (x,y),m in dirs.items():
        a_.annotate('',xy=(x,y),xytext=(0,0),arrowprops=dict(arrowstyle='-|>',color=B,lw=1.2,mutation_scale=9),zorder=3)
        if m>1: a_.text(1.2*x,1.2*y+(0.13 if abs(y)<.01 else 0),f'×{m}',ha='center',va='center',fontsize=8.5,color=B)
    a_.set_xlim(-1.35,1.35); a_.set_ylim(-1.3,1.3); a_.set_aspect('equal'); a_.axis('off')
    a_.set_title(f'n = {n}',fontsize=10)
    a_.text(0,-1.5,f'c₃₀({n}) = {int(round(S.real))}'.replace('-','−'),ha='center',fontsize=10.5,color=O,fontweight='bold')
plt.subplots_adjust(left=0.01,right=0.99,top=0.9,bottom=0.1,wspace=0.05)
plt.savefig('ramanujan_fleches.svg'); plt.savefig('ramanujan_fleches.png',dpi=110)

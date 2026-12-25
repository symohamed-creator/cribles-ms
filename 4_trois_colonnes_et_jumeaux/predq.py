# Prévisions exactes à H fini (M tours) pour les triplets de colonnes de la roue 6q de même reste modulo 6,
# et comparaison aux mesures de cumq, regroupées selon J (somme de Legendre).
import subprocess,sys,itertools,json,numpy as np
from math import gcd,log
from consts import consts_str
q=int(sys.argv[1]); M=int(sys.argv[2]); files=sys.argv[3:]
N=6*q; C2,C3=consts_str(N); rho=N/(2*(q-1))
def psi(a): a%=q; return 0 if a==0 else (1 if pow(a,(q-1)//2,q)==1 else -1)
def J(u,v): return sum(psi(s)*psi(s+u)*psi(s+v) for s in range(q))
mes={}
for f in files:
    for l in open(f).read().split('\n')[1:]:
        w=l.split()
        if len(w)==5: mes.setdefault((int(w[0]),int(w[1]),int(w[2])),[]).append((float(w[3]),float(w[4])))
cache={}; rows=[]
for (a,b,c),v in mes.items():
    m=np.mean([x[0] for x in v]); e=np.sqrt(sum(x[1]**2 for x in v))/len(v)
    k=(b-a,c-a)
    if k not in cache:
        cache[k]=rho*rho*float(subprocess.run(['./tripa',str(N),str(k[0]),str(k[1]),C2,C3,str(M)],capture_output=True,text=True).stdout.split()[1])
    rows.append((J(b-a,c-a),m,e,cache[k]))
R=np.array(rows); x=R[:,3];y=R[:,1];e=R[:,2]
print('q=%d : %d triplets ; pente mesure/prevision = %.3f +- %.3f ; chi2/n = %.2f'%(q,len(R),np.sum(x*y/e**2)/np.sum(x*x/e**2),1/np.sqrt(np.sum(x*x/e**2)),np.mean(((y-x)/e)**2)))
out={}
for j in sorted(set(R[:,0])):
    s=R[R[:,0]==j]; out[int(j)]=(len(s),s[:,1].mean(),np.sqrt((s[:,2]**2).sum())/len(s),s[:,3].mean())
    print('J=%+d  n=%3d  mesure %.4f +- %.4f   prevu %.4f'%(j,len(s),out[int(j)][1],out[int(j)][2],out[int(j)][3]))
# pente en J : mesurée et prévue
Js=R[:,0]; print('pente en J : mesuree %.5f +- %.5f ; prevue %.5f'%(np.sum(Js*(y-y.mean())/e**2)/np.sum(Js*Js/e**2),1/np.sqrt(np.sum(Js*Js/e**2)),np.sum(Js*(x-x.mean()))/np.sum(Js*Js)))
json.dump({'rows':rows,'groupes':out},open('res_q%d.json'%q,'w'))

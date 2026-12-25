# Compare les cumulants des entiers criblés (crible3) aux séries singulières exactes (pred30_300.json).
import json,sys,numpy as np
P=json.load(open(sys.argv[1]))
for f in sys.argv[2:]:
    T={};C={}
    for l in open(f):
        w=l.split()
        if w[0]=='T': T[' '.join(w[1:4])]=(float(w[4]),float(w[5]))
        if w[0]=='C': C[' '.join(w[1:3])]=(float(w[3]),float(w[4]))
    print(f,open(f).readline().strip())
    for nom,D,Pd in (('triplets',T,P['T']),('paires',C,P['C'])):
        x=np.array([Pd[k] for k in D]);y=np.array([D[k][0] for k in D]);e=np.array([D[k][1] for k in D])
        s=np.sum(x*y/e**2)/np.sum(x*x/e**2); se=1/np.sqrt(np.sum(x*x/e**2))
        print(' ',nom,len(x),'pente mesure/prevision %.4f +- %.4f'%(s,se),'chi2/n %.2f'%np.mean(((y-x)/e)**2),'corr %.4f'%np.corrcoef(x,y)[0,1])

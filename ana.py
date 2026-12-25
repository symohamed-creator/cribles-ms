import numpy as np,sys
rows={'SG':[],'J':[]}
for f in ('lo.txt','hi.txt'):
    for line in open(f):
        t=line.split(); rows[t[1]].append([float(x) for x in t[2:]])
pairs={'SG':[((0,1),'11–23',-0.3574),((0,2),'11–29',-0.3574),((1,2),'23–29',-0.3724)],
       'J':[((0,1),'11–17',-0.3571),((0,2),'11–29',-0.4987),((1,2),'17–29',-0.4987)]}
for fam in ('SG','J'):
    R=np.array(rows[fam]); print(fam,'lots',len(R))
    for k,((a,b),lab,pred) in enumerate(pairs[fam]):
        S=[];num_t=0;den_t=0
        for r in R:
            mu=r[6];mu2=r[7];mt=r[8];d=r[3:6];dm=r[9:12]
            ea,eb=d[a]/mu,d[b]/mu
            num=r[k]-eb*dm[a]-ea*dm[b]+ea*eb*mu2
            S.append(num/mt);num_t+=num;den_t+=mt
        S=np.array(S); w=R[:,8]
        print(f'  {lab}: mesuré {num_t/den_t:+.3f} ± {S.std(ddof=1)/np.sqrt(len(S)):.3f}   prévu {pred:+.3f}')

from ana import sums
import math
def run(h,segs,thr):
    same,cross=sums(h)
    V=lambda a,b: (h/2)*((b*math.log(b)-b)-(a*math.log(a)-a)) + (-h/4+same)*(b-a)
    C=lambda a,b: (-h/4+cross)*(b-a)
    res=[]; base=[0.,0.,0.]; pbase=[0.,0.]; 
    for (f,start) in segs:
        for l in open(f):
            X,a,b,c=l.split(); X=int(X)
            res.append((X,float(a)+base[0],float(b)+base[1],float(c)+base[2],start))
        base=[res[-1][1],res[-1][2],res[-1][3]]
    # predicted mass only over covered x : segments [start, X]
    out=[]
    cov=[]  # list of covered intervals
    starts=[s for f,s in segs]; ends=[]
    for i,(f,s) in enumerate(segs):
        last=[int(l.split()[0]) for l in open(f)][-1]; cov.append((s,last))
    def pred(X):
        P=0;Pc=0
        for s,e in cov:
            if X<=s: break
            hi=min(X,e); P+=V(s,hi); Pc+=C(s,hi)
        return P,Pc
    x0=segs[0][1]
    mx={k:0 for k in ('r1','r5','chi0','chi1')}; traj=[]
    for X,a,b,c,s in res:
        P,Pc=pred(X); L=sum(min(X,e)-s0 for s0,e in cov if X>s0)
        e={'r1':(a-P),'r5':(b-P),'chi0':(a+b+2*c)-(2*P+2*Pc),'chi1':(a+b-2*c)-(2*P-2*Pc)}
        e={k:v/(h*L) for k,v in e.items()}
        if L>=thr:
            for k in e: mx[k]=max(mx[k],abs(e[k]))
        traj.append((X,e))
    print('h',h,'seuil longueur',thr)
    print(' max |E|/(hN) :',{k:round(v,4) for k,v in mx.items()})
    for X,e in traj[::max(1,len(traj)//8)]+[traj[-1]]:
        print(' ',f"{X:.2e}",{k:round(v,4) for k,v in e.items()})
run(100000,[('h5a.txt',125000000),('h5b.txt',10000000000)],2e9)
run(31623,[('h3.txt',12500000)],2e8)

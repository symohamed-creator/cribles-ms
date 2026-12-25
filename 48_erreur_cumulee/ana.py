import math,sys
C2=0.66016181584686957
def sums(h):
    spf=list(range(h+1))
    for i in range(2,int(h**.5)+1):
        if spf[i]==i:
            for j in range(i*i,h+1,i):
                if spf[j]==j: spf[j]=i
    def S(d):
        if d%2: return 0.0
        m=d; s=2*C2; seen=set()
        while m>1:
            p=spf[m]; m//=p
            if p>2 and p not in seen: seen.add(p); s*=(p-1)/(p-2)
        return s
    same=0.0; cross=0.0
    for d in range(1,h):
        w=h-d; s=S(d)
        same+=2*w*((0.5*s if d%6==0 else 0)-0.25)
        # croise : d>0 avec d%6==4 (n sur 1) ; d<0 avec |d|%6==2
        cross+=w*((s if d%6==4 else 0)-0.25)+w*((s if d%6==2 else 0)-0.25)
    return same,cross
def run(h,files,x0):
    same,cross=sums(h)
    rows=[]
    for f in files:
        for l in open(f):
            x,a,b,c=l.split(); rows.append((int(x),float(a),float(b),float(c)))
    rows.sort()
    # cumuls des fichiers separes : le second fichier repart de 0 a son debut
    out=[];off=[0,0,0];prev=None
    starts={}
    data=[]
    for f in files:
        L=[l.split() for l in open(f)]
        data.append((L,))
    # integrale predite de x0 a X de ((h/2)ln x - h/4 + same)
    def I(X):
        F=lambda t: (h/2)*(t*math.log(t)-t) + (-h/4+same)*t
        return F(X)-F(x0)
    def Ic(X): return (-h/4+cross)*(X-x0)
    base=[0,0,0]; start=x0; res=[]
    for L, in data:
        for row in L:
            X=int(row[0]); a,b,c=[float(v)+base[i] for i,v in enumerate(row[1:])]
            res.append((X,a,b,c))
        base=[res[-1][1],res[-1][2],res[-1][3]]
    mx={k:0 for k in ('r1','r5','chi0','chi1')}
    for X,a,b,c in res:
        P=I(X); Pc=Ic(X)
        e={'r1':a-P,'r5':b-P,'chi0':(a+b+2*c)-(2*P+2*Pc),'chi1':(a+b-2*c)-(2*P-2*Pc)}
        for k in e: mx[k]=max(mx[k],abs(e[k])/(h*X))
    X,a,b,c=res[-1]; P=I(X);Pc=Ic(X)
    fin={'r1':(a-P)/(h*X),'r5':(b-P)/(h*X),'chi0':((a+b+2*c)-(2*P+2*Pc))/(h*X),'chi1':((a+b-2*c)-(2*P-2*Pc))/(h*X)}
    print('h',h,'x0',x0,'X',X,'same/h',round(same/h,4),'cross/h',round(cross/h,4))
    print(' max |E|/(hN):',{k:round(v,4) for k,v in mx.items()})
    print(' final E/(hN):',{k:round(v,4) for k,v in fin.items()})
    return res

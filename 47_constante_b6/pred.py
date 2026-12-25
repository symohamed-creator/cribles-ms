import math,sys
C2=0.66016181584686957
def pred(N,h):
    # S(d) pour d multiple de 6
    H=h; spf=list(range(H+1))
    for i in range(2,int(H**.5)+1):
        if spf[i]==i:
            for j in range(i*i,H+1,i):
                if spf[j]==j: spf[j]=i
    off=0.0
    for d in range(1,H):
        w=H-d
        t=-0.25
        if d%6==0:
            m=d; S=2*C2; seen=set()
            while m>1:
                p=spf[m]; m//=p
                if p>2 and p not in seen: seen.add(p); S*=(p-1)/(p-2)
            t+=0.5*S
        off+=2*w*t
    mln=math.log(N)+2*math.log(2)-1
    V=h/2*mln - h/4 + off
    return V, mln

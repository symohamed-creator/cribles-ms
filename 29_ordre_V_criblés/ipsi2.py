import numpy as np, math
N=20000; x=(np.arange(N)+0.5)/N
def run(name,W,Dw):
    w=W(x); r1=w.mean(); r2=(w*w).mean()
    ac=np.correlate(w,w,'full')[N-1:]/N/r1**2   # a(k/N), k=0..N-1
    a=lambda s: np.interp(np.abs(s),np.arange(N)/N,ac,right=0.0)
    lt=np.linspace(-7,0,70001); t=np.exp(lt); I=0.0
    vals=np.empty_like(t)
    for i in range(0,len(t),200):
        tt=t[i:i+200]; J=int(1/tt.min())+1; j=np.arange(1,J+1)
        S=a(0)+2*a(np.outer(tt,j)).sum(1)
        vals[i:i+200]=1-(r1**2/r2)*(S-1/tt)-1
    I=np.trapezoid(vals,lt)+(r1**2/r2)
    print("%-9s I_Ψ = %.4f   ln2π + D_w = %.4f"%(name,I,math.log(2*math.pi)+Dw))
run("net",lambda x: np.ones_like(x),-1.0)
run("triangle",lambda x: 1-np.abs(2*x-1),-1.14018)
run("sin²",lambda x: np.sin(np.pi*x)**2,-1.25350)

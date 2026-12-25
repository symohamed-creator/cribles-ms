# Goldbach : variance locale de r(M)/S(M) comparee au modele de Poisson
import numpy as np, sys
K=int(sys.argv[1]); X=1<<K
s=np.ones(X+1,bool); s[:2]=False
for i in range(2,int(X**.5)+1):
    if s[i]: s[i*i::i]=False
P=s.astype(np.float64); P[2]=0  # premiers impairs
n=1<<(K+1)
F=np.fft.rfft(P,n); r=np.fft.irfft(F*F,n)[:X+1]; r=np.rint(r)   # paires ordonnees p+q=M
# serie singuliere S(M) = 2 C2 prod_{p|M,p>2} (p-1)/(p-2)
C2=0.6601618158468696; S=np.full(X+1,2*C2)
pr=np.nonzero(s)[0]; pr=pr[pr>2]
for p in pr[pr<=X//2]:
    S[p::p]*=(p-1)/(p-2)
M=np.arange(X+1); ev=(M%2==0)&(M>=6)
Me=M[ev]; re=r[ev]; Se=S[ev]; y=re/Se
for W in (500,2000):
    k=np.ones(W)/W; A=np.convolve(y,k,'same')
    for lo,hi in ((X//8,X//4),(X//4,X//2),(X//2,X-W)):
        m=(Me>lo)&(Me<hi)
        rho=np.mean(Se[m]*(y[m]-A[m])**2/(2*A[m]))
        print(f"W={W} M dans [{lo:.2e},{hi:.2e}] : variance locale / Poisson = {rho:.3f} ; moyenne r = {re[m].mean():.0f}")
# echecs predits par Tchebychev local (dernier bloc)
m=(Me>X//2)&(Me<X-2000); A=np.convolve(y,np.ones(2000)/2000,'same')
V=np.sum(Se[m]**2*(y[m]-A[m])**2); main2=np.min((Se[m]*A[m])**2)
print("borne de Tchebychev locale sur les echecs du bloc :", V/main2, "  ln^2 X =",np.log(X)**2, " nb de pairs =",m.sum(), " min r =",re[m].min())

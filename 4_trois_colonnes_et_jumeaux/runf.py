import subprocess,sys
from consts import consts_str
from scan import phi
_c={}
def runf(N,c1,c2,H,D0=20000):
    if N not in _c: _c[N]=consts_str(N)
    C2,C3=_c[N]
    out=subprocess.run(['./tripf',str(N),str(c1),str(c2),C2,C3,str(H),str(D0)],capture_output=True,text=True).stdout
    K=float(out.strip().split('\n')[-1].split()[1][2:]); rho=N/phi(N)
    return rho*rho*K,out
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:]]
    for H in a[3:]:
        k,o=runf(a[0],a[1],a[2],H); print(o.strip()); print("kappa* =",round(k,5),flush=True)

# Previsions exactes a H fini (blocs alignes de M tours) pour les 56 triplets et les 28 paires du MS-30.
# Sous Hardy-Littlewood : covariance/(mu*lambda) = rho * F/M,  cumulant3/(mu*lambda^2) = rho^2 * G/M,
# ou lambda est la densite des premiers et rho = N/phi(N).  usage : python3 pred30.py M
import subprocess,sys,itertools,json
from consts import consts_str
M=int(sys.argv[1]); N=30; C2,C3=consts_str(N); rho=30/8
cls=[1,7,11,13,17,19,23,29]; T={};C={}
def run(d1,d2): return map(float,subprocess.run(['./tripa','30',str(d1),str(d2),C2,C3,str(M)],capture_output=True,text=True).stdout.split())
for a,b,c in itertools.combinations(cls,3):
    f,g=run(b-a,c-a); T["%d %d %d"%(a,b,c)]=rho*rho*g; C["%d %d"%(a,b)]=rho*f
f,g=run(29-23,29-23+1); C["23 29"]=rho*f
for a,b in itertools.combinations(cls,2):
    if "%d %d"%(a,b) not in C: f,g=run(b-a,29 if b-a<29 else 28); C["%d %d"%(a,b)]=rho*f
json.dump({'T':T,'C':C},open('pred30_%d.json'%(M*30),'w'),indent=0)
print(len(T),len(C))

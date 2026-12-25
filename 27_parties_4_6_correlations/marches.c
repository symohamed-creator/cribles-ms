// Marches de Brocard comme blocs : D = π+ − π− dans [p², q²), test de la loi universelle (conducteur 3)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  u64 P0=strtoull(argv[1],0,10), P1=strtoull(argv[2],0,10);
  u64 X0=P0*P0, X1=P1*P1+10*P1;
  u64 lim=(u64)sqrt((double)X1)+10; char*sp=calloc(lim+1,1); u64*pr=malloc(sizeof(u64)*lim); long np=0;
  for(u64 i=2;i<=lim;i++) if(!sp[i]){pr[np++]=i; for(u64 j=i*i;j<=lim;j+=i) sp[j]=1;}
  // liste des premiers p dans [P0, P1] et leur suivant
  long i0=0; while(pr[i0]<P0) i0++;
  long i1=i0; while(pr[i1]<=P1) i1++;
  u64 SEG=1ULL<<26; char*s=malloc(SEG);
  long cur=i0; u64 a=pr[cur]*pr[cur], b=pr[cur+1]*pr[cur+1];
  long cp=0,cm=0; double S_D2=0,S_E=0,S_pred=0,S_D=0; long nm=0;
  double g=0.5772156649015329+log(2*M_PI);
  for(u64 L=X0; L<X1 && cur<i1; L+=SEG){
    u64 R=L+SEG; memset(s,1,SEG);
    for(long k=0;k<np;k++){u64 p=pr[k]; if(p*p>=R)break; u64 st=((L+p-1)/p)*p; if(st<p*p)st=p*p; for(u64 j=st;j<R;j+=p) s[j-L]=0;}
    for(u64 n=L;n<R;n++){
      if(n>=b){ // fin de marche
        double H=(double)(b-a), lx=log((double)(a+b)/2), E=cp+cm, D=cp-cm;
        double lam=1-(log(H/M_E)+g-log(3.0))/lx;
        S_D2+=D*D; S_D+=D; S_E+=E; S_pred+=E*lam; nm++;
        cur++; if(cur>=i1) break; a=pr[cur]*pr[cur]; b=pr[cur+1]*pr[cur+1]; cp=cm=0; }
      if(n>=a && s[n-L] && n>3){ int r=n%6; if(r==1) cp++; else if(r==5) cm++; }
    }
  }
  printf("marches %ld ; Σ D² / Σ E·λ = %.4f ; Σ D² / Σ E = %.4f ; λ moyen prévu %.4f ; D moyen %.2f\n",nm,S_D2/S_pred,S_D2/S_E,S_pred/S_E,S_D/nm);
}

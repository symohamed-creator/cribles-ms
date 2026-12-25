// Variance des jumeaux par blocs : comparaison à l'identité 1 + δ[(1/H)Σ_{h≠0}(H−|h|)(S_f(h)−1) − 1]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  u64 X0=strtoull(argv[1],0,10), X1=strtoull(argv[2],0,10);
  int NH=3; int Hs[3]={972,9720,97200};
  u64 lim=(u64)sqrt((double)X1)+10; char*sp=calloc(lim+1,1); u64*pr=malloc(8*lim); long np=0;
  for(u64 i=2;i<=lim;i++) if(!sp[i]){pr[np++]=i; for(u64 j=i*i;j<=lim;j+=i) sp[j]=1;}
  // série S_f(h), h ≤ 97200, premiers ≤ 2e6
  int HM=97200; double *S=malloc(sizeof(double)*(HM+1));
  int QM=2000000; char *ip=calloc(QM+1,1); for(int i=2;i<=QM;i++) ip[i]=1; for(int i=2;(long)i*i<=QM;i++) if(ip[i]) for(int j=i*i;j<=QM;j+=i) ip[j]=0;
  double Cg=0; for(int q=5;q<=QM;q++) if(ip[q]) Cg+=log((double)q*(q-4)/((double)(q-2)*(q-2)));
  for(int h=1;h<=HM;h++){
    if(h%2 || h%3){ S[h]=0; continue; }
    double L=Cg+log(2.0)+log(3.0);
    for(int q=5;q<=HM+2;q++) if(ip[q]){ int r=h%q; double g=log((double)q*(q-4)/((double)(q-2)*(q-2))), f;
      if(r==0) f=log((double)q/(q-2)); else if(r==2||r==q-2) f=log((double)q*(q-3)/((double)(q-2)*(q-2))); else continue;
      L+=f-g; }
    S[h]=exp(L);
  }
  double pred_corr[3];
  for(int k=0;k<NH;k++){ int H=Hs[k]; double T=0; for(int h=1;h<H;h++) T+=(H-h)*(S[h]-1); pred_corr[k]=2*T/H-1; }
  // densité locale des jumeaux ≈ 2C2/(ln x ln(x+2))
  double C2=0.6601618158468696;
  // comptage
  u64 SEG=97200ULL*200; char*s=malloc(SEG+2);
  double V[3]={0},Mn[3]={0},P[3]={0};
  for(u64 L=X0; L+SEG<=X1; L+=SEG){
    u64 R=L+SEG+2; memset(s,1,SEG+2);
    for(long i=0;i<np;i++){u64 p=pr[i]; if(p*p>=R)break; u64 st=((L+p-1)/p)*p; for(u64 j=st;j<R;j+=p) s[j-L]=0;}
    for(int k=0;k<NH;k++){ int H=Hs[k];
      for(u64 b=L;b+H<=L+SEG;b+=H){ int c=0; for(u64 n=b;n<b+H;n++) if(s[n-L]&&s[n-L+2]) c++;
        double lx=log((double)b+H/2), d=2*C2/(lx*lx), mu=d*H; V[k]+=(c-mu)*(c-mu); Mn[k]+=mu; P[k]+=mu*(1+d*pred_corr[k]); } }
  }
  for(int k=0;k<NH;k++) printf("H=%d  Var/moyenne mesuré %.4f  prévu %.4f  rapport %.4f\n",Hs[k],V[k]/Mn[k],P[k]/Mn[k],V[k]/P[k]);
}

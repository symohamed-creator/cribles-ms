#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64;
static unsigned char *comp; static u64 M;
#define ISP(n) (!(comp[(n)>>3]&(1<<((n)&7))))
int main(){
  M=820000000ULL; comp=calloc(M/8+1,1); comp[0]|=3;
  for(u64 i=2;i*i<=M;i++) if(ISP(i)) for(u64 j=i*i;j<=M;j+=i) comp[j>>3]|=1<<(j&7);
  // 1. K_j : p ≤ X, 2^j(p+1)−1 premier
  u64 X=2000000; double C2=0.6601618158468696;
  for(int j=1;j<=6;j++){ long cnt=0; double pred=0; u64 t=1ULL<<j;
    for(u64 p=3;p<=X;p++) if(ISP(p)){ u64 n=t*(p+1)-1; if(ISP(n)) cnt++; }
    // K_j
    double K=2*C2; u64 m=t-1; for(u64 q=3;q<=m;q+=2) if(m%q==0 && ISP(q)) K*=(double)(q-1)/(q-2);
    for(double u=3;u<=X;u+=1) pred+=1.0/(log(u)*log(t*u));
    printf("j=%d compté %ld prévu %.0f rapport %.4f (K=%.4f)\n",j,cnt,K*pred,cnt/(K*pred),K);
  }
  // 2. plus petit j pour p ≤ 2e5, j ≤ 12 (2^12·2e5 < M)
  long hist[14]={0}; long np=0;
  for(u64 p=3;p<=200000;p++) if(ISP(p)){ np++; int jj=13; for(int j=1;j<=12;j++){ u64 n=(1ULL<<j)*(p+1)-1; if(ISP(n)){jj=j;break;} } hist[jj]++; }
  long cum=0; printf("p ≤ 2e5 : %ld premiers\n",np);
  for(int j=1;j<=13;j++){ cum+=hist[j]; printf(" j=%d : %ld (cumul %.1f %%)\n",j,hist[j],100.0*cum/np); }
  return 0;
}

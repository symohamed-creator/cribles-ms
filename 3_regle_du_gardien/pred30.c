/* (30/8)(F(H)+E)/H exact, moyenné sur les paires de colonnes de même m : somme sur h = b-a mod 30, 0<|h|<H de (H-|h|) S(h), moins H^2/30. usage : pred30 H */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int c,char**v){ long H=atol(v[1]); long double CN=0.938896804759992L; uint32_t*lp=calloc(H+1,4); for(long i=2;i<=H;i++)if(!lp[i])for(long j=i;j<=H;j+=i)if(!lp[j])lp[j]=i;
  long double*T=calloc(30,sizeof(long double)); for(long h=1;h<H;h++){ long m=h; long double s=CN; while(m>1){ long p=lp[m]; while(m%p==0)m/=p; if(30%p)s*=(long double)(p-1)/(p-2);} long double w=(H-h)*s; T[h%30]+=w; T[(30-h%30)%30]+=w; }
  int cls[8]={1,7,11,13,17,19,23,29}; long double g[3]={0}; int n[3]={0};
  for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){ int d=cls[j]-cls[i]; int k=d%10==0?0:(d%6==0?1:2); g[k]+=(T[d]-(long double)H*H/30)/H*30/8; n[k]++; }
  printf("H=%ld  m=3 %.5Lf  m=5 %.5Lf  m=15 %.5Lf\n",H,g[0]/n[0],g[1]/n[1],g[2]/n[2]); return 0; }

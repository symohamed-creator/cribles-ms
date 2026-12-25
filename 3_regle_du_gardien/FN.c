/* F(H)/H exact : F(H) = somme sur 0<|h|<H, h = c (mod N), de (H-|h|)(S_N(h)-1),
   S_N(h) = C_N * prod_{p|h, p ne divise pas N} (p-1)/(p-2).   usage : ./FN N C_N H   (toutes les classes c paires utiles) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int c,char**v){ int N=atoi(v[1]); long double CN=strtold(v[2],0); long H=atol(v[3]);
  uint32_t*lp=calloc(H+1,4); for(long i=2;i<=H;i++)if(!lp[i])for(long j=i;j<=H;j+=i)if(!lp[j])lp[j]=i;
  long double*F=calloc(N,sizeof(long double));
  for(long h=1;h<H;h++){ long m=h; long double s=CN; while(m>1){ long p=lp[m]; while(m%p==0)m/=p; if(N%p)s*=(long double)(p-1)/(p-2); }
    long double w=(H-h)*(s-1); F[h%N]+=w; F[(N-h%N)%N]+=w; }
  for(int r=1;r<N;r++){ int g=r,b=N; while(b){int t=g%b;g=b;b=t;} printf("c=%d m=%d F/H=%.6Lf\n",r,N/g,F[r]/H); }
  return 0; }

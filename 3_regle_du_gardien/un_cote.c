/* Sommes d'un seul côté : S1(v) = somme sur 1<=m<H, m = v (mod 30), de (H-m)(S(m)-1), divisée par H. Kuperberg, lemme 3.1 :
   -(1/2)(8/30) Lambda(m')/phi(m') + terme en caractères impairs. usage : un_cote H */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int c,char**v){ long H=atol(v[1]); long double CN=0.938896804759992L; uint32_t*lp=calloc(H+1,4); for(long i=2;i<=H;i++)if(!lp[i])for(long j=i;j<=H;j+=i)if(!lp[j])lp[j]=i;
  long double T[30]={0}; for(long h=1;h<H;h++){ long m=h; long double s=CN; while(m>1){ long p=lp[m]; while(m%p==0)m/=p; if(30%p)s*=(long double)(p-1)/(p-2);} T[h%30]+=(H-h)*(s-1); }
  for(int r=2;r<=14;r+=2) printf("v=%2d : un cote %.6Lf   v=%2d : %.6Lf   somme %.6Lf\n",r,T[r]/H,30-r,T[30-r]/H,(T[r]+T[30-r])/H); return 0; }

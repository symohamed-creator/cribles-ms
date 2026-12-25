// Plus longue file de faux amis consécutifs sur un rayon, à l'intérieur de chaque marche ]p², q²[
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
int main(int argc,char**argv){
  u64 X=argc>1?strtoull(argv[1],0,10):10000000000ULL; u64 R=(u64)sqrt((double)X)+2;
  uint8_t *c=calloc(R+1,1); u64 *pr=malloc(sizeof(u64)*R); long np=0;
  for(u64 i=2;i<=R;i++){ if(!c[i]){pr[np++]=i; for(u64 j=i*i;j<=R;j+=i)c[j]=1;} }
  long mk=2; u64 lo=25, hi=49; long run[2]={0,0}, best[2]={0,0}; double worst=0; u64 wp=0; long wrun=0,wcells=0;
  double worst_tw=0; u64 wtp=0;
  const u64 S=1<<24; uint8_t *seg=malloc(S);
  for(u64 a=0;a<X;a+=S){ u64 b=a+S; if(b>X)b=X; memset(seg,0,b-a);
    for(long i=0;i<np && pr[i]*pr[i]<b;i++){ u64 p=pr[i]; u64 st=(a+p-1)/p*p; if(st<p*p)st=p*p; for(u64 j=st;j<b;j+=p) seg[j-a]=1; }
    for(u64 n=(a<26?26:a);n<b;n++){
      if(n>=hi){ u64 cells=(hi-lo)/6; long m=best[0]>best[1]?best[0]:best[1]; double r=(double)m/cells;
        if(pr[mk]>=11 && r>worst){worst=r;wp=pr[mk];wrun=m;wcells=cells;}
        if(pr[mk+1]-pr[mk]==2 && pr[mk]>=11 && r>worst_tw){worst_tw=r;wtp=pr[mk];}
        mk++; lo=pr[mk]*pr[mk]; hi=pr[mk+1]*pr[mk+1]; if(hi>X) goto fin; run[0]=run[1]=best[0]=best[1]=0; }
      int r=n%6; if(r!=1&&r!=5) continue; int k=(r==1)?0:1;
      if(seg[n-a]){ run[k]++; if(run[k]>best[k]) best[k]=run[k]; } else run[k]=0;
    } }
 fin:
  printf("plus longue file de faux amis / cases du rayon dans la marche : max %.3f (p=%llu, file %ld sur %ld cases) ; jumeaux max %.3f (p=%llu)\n",worst,(unsigned long long)wp,wrun,wcells,worst_tw,(unsigned long long)wtp);
}

// Comptes de premiers par colonne du MS-30, par blocs alignes, de A a B
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64;
static const int COL[8]={1,7,11,13,17,19,23,29};
int main(int c,char**v){
  u64 A=strtoull(v[1],0,10), B=strtoull(v[2],0,10); u64 H=strtoull(v[3],0,10); // H multiple de 30
  u64 R=(u64)sqrt((double)B)+2;
  char *s=calloc(R+1,1); u64 *pr=malloc(sizeof(u64)*R); int np=0;
  for(u64 i=2;i<=R;i++) if(!s[i]){ pr[np++]=i; for(u64 j=i*i;j<=R;j+=i) s[j]=1; }
  int idx[30]; for(int i=0;i<30;i++) idx[i]=-1; for(int i=0;i<8;i++) idx[COL[i]]=i;
  char *seg=malloc(H);
  for(u64 lo=A; lo+H<=B; lo+=H){
    memset(seg,0,H);
    for(int k=0;k<np;k++){ u64 p=pr[k]; if(p*p>=lo+H) break;
      u64 st=(lo+p-1)/p*p; if(st<p*p) st=p*p;
      for(u64 j=st;j<lo+H;j+=p) seg[j-lo]=1; }
    long cnt[8]={0};
    for(u64 j=0;j<H;j++) if(!seg[j]){ int r=(int)((lo+j)%30); if(idx[r]>=0) cnt[idx[r]]++; }
    for(int i=0;i<8;i++) printf("%ld ",cnt[i]); printf("\n");
  }
  return 0;
}

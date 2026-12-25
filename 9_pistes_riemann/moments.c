#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#define LIM 1000000001ULL
static uint8_t *bs;
#define ISP(n) (!(bs[(n)>>4]&(1<<(((n)>>1)&7))))
int main(){
  bs=calloc(LIM/16+1,1);
  for(uint64_t i=3;i*i<LIM;i+=2) if(ISP(i)) for(uint64_t j=i*i;j<LIM;j+=2*i) bs[j>>4]|=1<<((j>>1)&7);
  int A[6]={7,11,13,17,23,29}, Bq[2]={1,19};
  long cnt[30]={0}; double S1[6][2]={{0}},S2[6][2]={{0}},tot=0; double prevl=log(1e4);
  for(uint64_t n=7;n<LIM;n+=2){ if(!ISP(n)) continue; int r=n%30; if(r%2==0||r%3==0||r%5==0) continue;
      if(n>10000){ double l=log((double)n), dl=l-prevl; prevl=l; tot+=dl; double f=l/sqrt((double)n)*8;
        for(int i=0;i<6;i++)for(int j=0;j<2;j++){ double E=f*(cnt[A[i]]-cnt[Bq[j]]); S1[i][j]+=E*dl; S2[i][j]+=E*E*dl; } }
      cnt[r]++; }
  for(int j=0;j<2;j++)for(int i=0;i<6;i++){ double m=S1[i][j]/tot; printf("%d-%d moyenne %.3f variance %.3f\n",A[i],Bq[j],m,S2[i][j]/tot-m*m);} 
}

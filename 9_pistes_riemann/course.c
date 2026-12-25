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
  long cnt[30]={0}; double lead[6][2]={{0}}, tot=0; double prevl=log(7.0);
  uint64_t chk=1000000;
  for(uint64_t n=7;n<LIM;n+=2){ if(!ISP(n)) continue; int r=n%30; if(r==1||r==7||r==11||r==13||r==17||r==19||r==23||r==29){
      double l=log((double)n), dl=l-prevl; prevl=l; tot+=dl;
      for(int i=0;i<6;i++)for(int j=0;j<2;j++){ long d=cnt[A[i]]-cnt[Bq[j]]; if(d>0)lead[i][j]+=dl; else if(d==0) lead[i][j]+=dl/2; }
      cnt[r]++; }
    if(n>chk){ printf("X=%.0e",(double)chk); for(int j=0;j<2;j++)for(int i=0;i<6;i++) printf(" %d>%d:%.4f",A[i],Bq[j],lead[i][j]/tot); printf("\n"); chk*=10;}
  }
  printf("X=1e9"); for(int j=0;j<2;j++)for(int i=0;i<6;i++) printf(" %d>%d:%.4f",A[i],Bq[j],lead[i][j]/tot); printf("\n");
}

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
  int cls[8]={1,7,11,13,17,19,23,29}; int idx[30]; for(int i=0;i<30;i++)idx[i]=-1; for(int i=0;i<8;i++)idx[cls[i]]=i;
  int sq[8]={1,0,0,0,0,1,0,0};
  long cnt[8]={0}; double w[8]={0};
  // mesures : longueur ou D0>0 (paire 7 vs 19 et agrégat), D12>0 ; à partir de x0=1000
  double len0=0,len12=0,lenp0=0,lenp12=0,tot=0; double log0=0,logtot=0;
  uint64_t prev=1000; double D0=0,D12=0,P0=0,P12=0;
  uint64_t chk=10000;
  for(uint64_t n=7;n<LIM;n+=2){ if(!ISP(n)) continue; int r=n%30; int i=idx[r]; if(i<0)continue;
    if(n>1000){ double L=(double)(n-prev); tot+=L; if(D0>0)len0+=L; if(D12>0)len12+=L; if(P0>0)lenp0+=L; if(P12>0)lenp12+=L;
       double lg=log((double)n)-log((double)prev); logtot+=lg; if(D0>0)log0+=lg; prev=n; }
    cnt[i]++; w[i]+=1/sqrt((double)n);
    double ns=0,s=0,nsw=0,sw=0; for(int k=0;k<8;k++){ if(sq[k]){s+=cnt[k];sw+=w[k];} else {ns+=cnt[k];nsw+=w[k];} }
    D0=ns/6-s/2; D12=nsw/6-sw/2; P0=cnt[1]-cnt[5]; P12=w[1]-w[5];
    if(n>chk){ printf("x=%.0e D0=%.1f D12=%.5f lnlnx/4=%.5f  part(D0>0)=%.4f part(D12>0)=%.4f  paire7-19: %.4f %.4f  logpart=%.4f\n",(double)chk,D0,D12,log(log((double)chk))/4,len0/tot,len12/tot,lenp0/tot,lenp12/tot,log0/logtot); chk*=10;}
  }
  printf("final D0=%.1f D12=%.5f part D0>0 %.5f D12>0 %.5f paire %.5f %.5f\n",D0,D12,len0/tot,len12/tot,lenp0/tot,lenp12/tot);
  return 0;}

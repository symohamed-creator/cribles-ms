// Erreur cumulee : pour h fixe, x entier de A a B, cumule Δ1², Δ5², Δ1Δ5 ; sortie tous les STEP
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  uint64_t h=strtoull(argv[1],0,10),A=strtoull(argv[2],0,10),B=strtoull(argv[3],0,10),STEP=strtoull(argv[4],0,10);
  const double SC=4294967296.0;
  uint64_t lim=(uint64_t)sqrt((double)(B+h))+2; char*bs=calloc(lim+1,1); uint32_t*bp=malloc(4*lim); int nb=0;
  for(uint64_t i=2;i<=lim;i++) if(!bs[i]){ bp[nb++]=i; for(uint64_t j=i*i;j<=lim;j+=i) bs[j]=1; }
  const uint64_t SEG=1<<24; uint64_t W=SEG+h+2;
  char*sv=malloc(W); int64_t*w1=malloc(8*W),*w5=malloc(8*W);
  int64_t S1=0,S5=0; // fenetre ]x,x+h]
  // init pour x=A : premiers dans ]A, A+h]
  long double a11=0,a55=0,a15=0; double hh=h/2.0;
  for(uint64_t s0=A; s0<B; s0+=SEG){
    uint64_t s1=s0+SEG; if(s1>B) s1=B; // x in [s0,s1)
    uint64_t lo=s0+1, hi=s1+h; uint64_t len=hi-lo+1; memset(sv,0,len);
    for(int i=0;i<nb;i++){ uint64_t p=bp[i]; if(p*p>hi) break; uint64_t st=((lo+p-1)/p)*p; if(st<p*p) st=p*p; for(uint64_t j=st;j<=hi;j+=p) sv[j-lo]=1; }
    for(uint64_t j=0;j<len;j++){ uint64_t n=lo+j; w1[j]=w5[j]=0; if(!sv[j]&&n>=5){int m=n%6; int64_t v=(int64_t)llround(log((double)n)*SC); if(m==1)w1[j]=v; else if(m==5)w5[j]=v;} }
    if(s0==A){ S1=S5=0; for(uint64_t j=0;j<h;j++){S1+=w1[j];S5+=w5[j];} }
    for(uint64_t x=s0;x<s1;x++){
      uint64_t j=x-s0; // window ]x,x+h] = indices j..j+h-1
      double d1=S1/SC-hh, d5=S5/SC-hh;
      a11+=d1*d1; a55+=d5*d5; a15+=d1*d5;
      S1+=w1[j+h]-w1[j]; S5+=w5[j+h]-w5[j];
      if((x+1-A)%STEP==0) printf("%llu %.10Le %.10Le %.10Le\n",(unsigned long long)(x+1),a11,a55,a15);
    }
  }
}

// Variance par rayon des fenetres ]x,x+h], x entier dans [A,B), h = c*sqrt(N)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define NH 3
typedef struct { uint64_t *q; int head,tail,cap; double S; uint64_t x; long double acc; uint64_t h; } St;
static uint64_t A,B; 
static void advance(St*s,uint64_t to){ // accumulate on [s->x,to) clipped to [A,B)
  if(to<=s->x) return;
  uint64_t lo=s->x>A?s->x:A, hi=to<B?to:B;
  if(hi>lo){ long double d=(long double)s->S-(long double)s->h/2; s->acc+=(long double)(hi-lo)*d*d; }
  s->x=to;
}
static void feed(St*s,uint64_t p,double lp){
  uint64_t e=p-s->h;
  while(s->head!=s->tail && s->q[s->head]<=e){ uint64_t q=s->q[s->head]; advance(s,q); s->S-=log((double)q); s->head=(s->head+1)%s->cap; }
  advance(s,e); s->S+=lp; s->q[s->tail]=p; s->tail=(s->tail+1)%s->cap;
}
int main(int argc,char**argv){
  double N=atof(argv[1]); A=strtoull(argv[2],0,10); B=strtoull(argv[3],0,10);
  double cs[NH]={0.5,1,2}; St st[2][NH];
  uint64_t hmax=0;
  for(int r=0;r<2;r++)for(int k=0;k<NH;k++){St*s=&st[r][k]; s->h=(uint64_t)llround(cs[k]*sqrt(N)); if(s->h>hmax)hmax=s->h;
    s->cap=1<<16; s->q=malloc(8*s->cap); s->head=s->tail=0; s->S=0; s->acc=0;}
  uint64_t lo=A-hmax-1, hi=B+hmax+1; // primes in (lo,hi]
  for(int r=0;r<2;r++)for(int k=0;k<NH;k++) st[r][k].x=lo;
  uint64_t lim=(uint64_t)sqrt((double)hi)+2; char*bs=calloc(lim+1,1); uint32_t*bp=malloc(4*lim); int nb=0;
  for(uint64_t i=2;i<=lim;i++) if(!bs[i]){ bp[nb++]=i; for(uint64_t j=i*i;j<=lim;j+=i) bs[j]=1; }
  const uint64_t SEG=1<<24; char*seg=malloc(SEG);
  for(uint64_t s0=lo+1; s0<=hi; s0+=SEG){
    uint64_t s1=s0+SEG-1; if(s1>hi) s1=hi; uint64_t len=s1-s0+1; memset(seg,0,len);
    for(int i=0;i<nb;i++){ uint64_t p=bp[i]; if(p*p>s1) break; uint64_t st0=((s0+p-1)/p)*p; if(st0<p*p) st0=p*p; for(uint64_t j=st0;j<=s1;j+=p) seg[j-s0]=1; }
    for(uint64_t j=0;j<len;j++) if(!seg[j]){ uint64_t n=s0+j; if(n<5) continue; int m=n%6; int r=(m==1)?0:(m==5)?1:-1; if(r<0) continue;
      double lp=log((double)n); for(int k=0;k<NH;k++) feed(&st[r][k],n,lp); }
  }
  for(int r=0;r<2;r++)for(int k=0;k<NH;k++){ advance(&st[r][k],B); printf("%d %d %llu %.6Le\n",r?5:1,k,(unsigned long long)st[r][k].h,st[r][k].acc); }
}

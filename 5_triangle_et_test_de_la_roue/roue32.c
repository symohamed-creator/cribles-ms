/* Le test de la roue sur tous les composés impairs de [A, B[ (B <= 2^32) : aucun ne doit être accepté.
   Pour aller vite : un composé accepté vérifie le critère d'Euler en base r* (proposition démontrée) ; on ne lance la roue
   complète que sur ceux qui passent ce filtre. Les premiers sont toujours acceptés (démontré) et ne sont pas retestés.
   usage : ./roue32 A B */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static int R; static u64 N;
static void mul(u64*a,u64*b,u64*c){ u64 t[64]; for(int i=0;i<R;i++)t[i]=0;
  for(int i=0;i<R;i++){ if(!a[i])continue; for(int j=0;j<R;j++){ int k=i+j; if(k>=R)k-=R; t[k]=(t[k]+a[i]*b[j])%N; } }
  memcpy(c,t,R*sizeof(u64)); }
static int roue(u64 n,int r){ R=r; N=n; u64 b[64]={0},a[64]={0}; b[0]=n-1; b[1]=1; a[0]=1;
  for(u64 e=n;e;e>>=1){ if(e&1)mul(a,b,a); mul(b,b,b); }
  u64 w[64]={0}; w[n%r]=1; w[0]=(w[0]+n-1)%n; for(int i=0;i<r;i++)if(a[i]!=w[i])return 0; return 1; }
static u64 pw(u64 a,u64 e,u64 n){ u64 x=1; a%=n; for(;e;e>>=1){ if(e&1)x=x*a%n; a=a*a%n; } return x; }
int main(int c,char**v){ u64 A=strtoull(v[1],0,10),B=strtoull(v[2],0,10); if(A<5)A=5; A|=1;
  static int pr[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61}; int sp[7000],ns=0; char cp[65537]={0};
  for(int i=2;i<65536;i++)if(!cp[i]){ if(i>2)sp[ns++]=i; for(long j=(long)i*i;j<65536;j+=i)cp[j]=1; }
  const u64 SEG=1<<22; char*s=malloc(SEG); long ncomp=0,nfil=0,nacc=0,nsans=0; int rmax=0;
  for(u64 lo=A;lo<B;lo+=2*SEG){ u64 hi=lo+2*SEG; if(hi>B)hi=B; memset(s,0,SEG);   /* s[i] : lo+2i composé */
    for(int k=0;k<ns;k++){ u64 p=sp[k]; if(p*p>=hi)break; u64 st=((lo+p-1)/p)*p; if(st%2==0)st+=p; if(st<p*p)st=p*p; for(u64 x=st;x<hi;x+=2*p)s[(x-lo)/2]=1; }
    for(u64 n=lo;n<hi;n+=2){ if(!s[(n-lo)/2])continue; ncomp++; int r=0,div=0;
      for(int i=0;i<17;i++){ int p=pr[i]; u64 m=n%p; if(m==0){div=1;break;} if((m*m)%p!=1){r=p;break;} }
      if(div)continue; if(!r){nsans++;continue;} if(r>rmax)rmax=r;
      int leg=(pw(n%r,(r-1)/2,r)==1)?1:-1; u64 base=(r%4==1)?(u64)r:n-(u64)r; u64 e=pw(base,(n-1)/2,n);
      if(!((leg==1&&e==1)||(leg==-1&&e==n-1)))continue; nfil++;
      if(roue(n,r)){ nacc++; printf("ACCEPTE %llu r=%d\n",(unsigned long long)n,r); } } }
  printf("[%llu, %llu[ : %ld composes impairs, %ld passent le filtre d'Euler, %ld acceptes par la roue, %ld sans roue <= 61, plus grande roue %d\n",(unsigned long long)A,(unsigned long long)B,ncomp,nfil,nacc,nsans,rmax); return 0; }

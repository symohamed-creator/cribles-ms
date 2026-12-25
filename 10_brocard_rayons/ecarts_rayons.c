// Écarts records sur chaque rayon (6k+1 et 6k-1) jusqu'à Y, crible segmenté sur les seules cases 6k±1.
// Usage : ./gaps Y [debut]   (debut multiple du segment ; pour paralléliser, on fusionne ensuite)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef unsigned long long u64;
#define S (1<<19)   // nombre de k par segment
int main(int argc,char**argv){
  u64 Y=strtoull(argv[1],0,10); u64 K0=argc>2?strtoull(argv[2],0,10):1;
  u64 r=(u64)sqrt((double)Y)+2; char*c=calloc(r+1,1); u64*pr=malloc(sizeof(u64)*r/2); long np=0;
  for(u64 i=2;i<=r;i++){ if(c[i])continue; if(i>=5) pr[np++]=i; for(u64 j=i*i;j<=r;j+=i) c[j]=1; }
  // pour chaque premier, prochain k à rayer sur chaque rayon : 6k-1 ≡ 0 et 6k+1 ≡ 0 (mod p)
  u64 *nm=malloc(8*np), *np1=malloc(8*np);
  for(long i=0;i<np;i++){ u64 p=pr[i]; long long t0=0,t1=1,r0=p,r1=6; while(r1){ long long qq=r0/r1,tt; tt=t0-qq*t1;t0=t1;t1=tt; tt=r0-qq*r1;r0=r1;r1=tt; } u64 inv6=(u64)((t0%(long long)p+p)%p);
    // 6k ≡ 1 mod p  -> k ≡ inv6 ; 6k ≡ -1 -> k ≡ p-inv6
    u64 km=inv6, kp=p-inv6; // k pour 6k-1 ≡0 : 6k≡1 ; pour 6k+1≡0 : 6k≡-1
    // premier k >= K0, en évitant de rayer p lui-même
    u64 a=km; if(a<K0) a+=((K0-a+p-1)/p)*p; if(6*a-1==p) a+=p; nm[i]=a;
    u64 b=kp; if(b<K0) b+=((K0-b+p-1)/p)*p; if(6*b+1==p) b+=p; np1[i]=b; }
  unsigned char *M=malloc(S), *P=malloc(S);
  u64 last[2]={0,0}, best[2]={0,0}, bend[2]={0,0}; double bratio[2]={0,0};
  u64 Kmax=(Y+1)/6;
  for(u64 K=K0; K<=Kmax; K+=S){ u64 len=S; if(K+len>Kmax+1) len=Kmax+1-K;
    memset(M,1,len); memset(P,1,len);
    for(long i=0;i<np;i++){ u64 p=pr[i]; if(p*p>6*(K+len)+1) break;
      u64 a=nm[i]; if(a<K) a+=((K-a+p-1)/p)*p; for(;a<K+len;a+=p) M[a-K]=0; nm[i]=a;
      u64 b=np1[i]; if(b<K) b+=((K-b+p-1)/p)*p; for(;b<K+len;b+=p) P[b-K]=0; np1[i]=b; }
    for(u64 j=0;j<len;j++){ u64 k=K+j;
      if(M[j]){ u64 n=6*k-1; if(n>=5 && n<=Y){ if(last[1]){ u64 g=n-last[1]; if(g>best[1]){best[1]=g;bend[1]=n;} } last[1]=n; } }
      if(P[j]){ u64 n=6*k+1; if(n<=Y){ if(last[0]){ u64 g=n-last[0]; if(g>best[0]){best[0]=g;bend[0]=n;} } last[0]=n; } } }
  }
  printf("Y=%llu : rayon + record %llu (fin %llu) ; rayon - record %llu (fin %llu)\n",Y,best[0],bend[0],best[1],bend[1]);
}

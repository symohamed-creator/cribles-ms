/* Composés n <= B, premiers à 2r et sans facteur <= 7, qui passent la roue à r rayons : (x-1)^n = x^n - 1 mod (n, x^r - 1).
   usage : ./rouer r B */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static int R; static u64 N;
static void mul(u64*a,u64*b,u64*c){ u64 t[64]; for(int i=0;i<R;i++)t[i]=0;
  for(int i=0;i<R;i++){ if(!a[i])continue; for(int j=0;j<R;j++){ int k=i+j; if(k>=R)k-=R; t[k]=(t[k]+(u128)a[i]*b[j])%N; } }
  memcpy(c,t,R*sizeof(u64)); }
static int roue(u64 n,int r){ R=r; N=n; u64 b[64]={0},a[64]={0}; b[0]=n-1; b[1]=1; a[0]=1;
  for(u64 e=n;e;e>>=1){ if(e&1)mul(a,b,a); mul(b,b,b); }
  u64 w[64]={0}; w[n%r]=1; w[0]=(w[0]+n-1)%n; for(int i=0;i<r;i++)if(a[i]!=w[i])return 0; return 1; }
static u64 pw(u64 a,u64 e,u64 n){ u64 x=1; a%=n; for(;e;e>>=1){ if(e&1)x=(u128)x*a%n; a=(u128)a*a%n; } return x; }
int main(int c,char**v){ int r=atoi(v[1]); u64 B=strtoull(v[2],0,10); char*s=calloc(B+1,1); for(u64 i=2;i*i<=B;i++)if(!s[i])for(u64 j=i*i;j<=B;j+=i)s[j]=1;
  long nb=0,ok=0; long rs=(r%4==1)?r:-r;
  for(u64 n=11;n<=B;n+=2){ if(!s[n]||n%3==0||n%5==0||n%7==0||n%r==0)continue; if(pw(2,n-1,n)!=1 && 0)continue; 
    /* filtre rapide : la roue entraine (x-1)^n = x^n - 1 en x = toute racine ; pas de filtre ici */
    if(!roue(n,r))continue; nb++;
    int leg=(pw(n%r,(r-1)/2,r)==1)?1:-1; u64 base=(rs>0)?(u64)rs%n:(n-((u64)(-rs)%n))%n; u64 e=pw(base,(n-1)/2,n);
    int good=(leg==1)?(e==1):(e==n-1); ok+=good; if(nb<=6||!good)printf("r=%d n=%llu n mod r=%llu  r*^((n-1)/2)=%s  (n/r)=%d %s\n",r,(unsigned long long)n,(unsigned long long)(n%r),e==1?"+1":(e==n-1?"-1":"autre"),leg,good?"":"ECHEC"); }
  printf("r=%d : %ld composes passent la roue sous %llu ; critere d'Euler en base r* verifie pour %ld\n",r,nb,(unsigned long long)B,ok); return 0; }

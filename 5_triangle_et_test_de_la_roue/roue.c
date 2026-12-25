/* Le test de la roue : n impair > 3. r = plus petit premier avec r ne divisant pas n et n^2 != 1 (mod r).
   n est accepte si (x-1)^n = x^n - 1 modulo (n, x^r - 1). Verification : aucun compose accepte, aucun premier refuse, jusqu'a la borne.
   usage : ./roue borne */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static int R; static u64 N;
static void mul(u64*a,u64*b,u64*c){ u64 t[64]; for(int i=0;i<R;i++)t[i]=0;
  for(int i=0;i<R;i++){ if(!a[i])continue; for(int j=0;j<R;j++){ int k=i+j; if(k>=R)k-=R; t[k]=(t[k]+(u128)a[i]*b[j])%N; } }
  memcpy(c,t,R*sizeof(u64)); }
int roue(u64 n,int*rr){ static int pr[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61}; int r=0;
  for(int i=0;i<18;i++){ int p=pr[i]; if(n%p==0){ if(n==(u64)p)return 1; return 0; } u64 m=n%p; if(p>2&&(m*m)%p!=1){ r=p; break; } }
  if(!r)return -1; R=r; N=n; *rr=r; u64 b[64]={0},a[64]={0}; b[0]=n-1; b[1]=1; a[0]=1;
  for(u64 e=n;e;e>>=1){ if(e&1)mul(a,b,a); mul(b,b,b); }
  u64 w[64]={0}; w[n%r]=1; w[0]=(w[0]+n-1)%n;
  for(int i=0;i<r;i++)if(a[i]!=w[i])return 0; return 1; }
int main(int c,char**v){ u64 B=strtoull(v[1],0,10); char*s=calloc(B+1,1); for(u64 i=2;i*i<=B;i++)if(!s[i])for(u64 j=i*i;j<=B;j+=i)s[j]=1;
  long bad=0,np=0,nc=0; int rmax=0,r; for(u64 n=5;n<=B;n+=2){ r=0; int t=roue(n,&r); if(r>rmax)rmax=r; if(t<0){printf("pas de roue pour %llu\n",(unsigned long long)n);continue;}
    if(t!=!s[n]){bad++; printf("ERREUR %llu\n",(unsigned long long)n);} if(s[n])nc++; else np++; }
  printf("borne %llu : %ld premiers, %ld composes, %ld erreurs, plus grande roue %d\n",(unsigned long long)B,np,nc,bad,rmax); return 0; }

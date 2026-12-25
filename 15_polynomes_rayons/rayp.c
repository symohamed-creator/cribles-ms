// Polynomes sur les deux rayons : comptes des n <= X avec f(n) premier, par classe de n mod 6
// et par rayon de la valeur f(n) mod 6 ; traces de la course tous les X/1000.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64; typedef __uint128_t u128;
static u64 mulm(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 pw(u64 b,u64 e,u64 m){u64 r=1;b%=m;while(e){if(e&1)r=mulm(r,b,m);b=mulm(b,b,m);e>>=1;}return r;}
static int mr(u64 n){ if(n<2) return 0; static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n==sp[i]) return 1; if(n%sp[i]==0) return 0; }
  u64 d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  static const u64 B[]={2,325,9375,28178,450775,9780504,1795265022};
  for(int i=0;i<7;i++){ u64 a=B[i]%n; if(a==0) continue; u64 x=pw(a,d,n); if(x==1||x==n-1) continue; int ok=0;
    for(int r=1;r<s;r++){ x=mulm(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
static u64 f(int which,u64 n){ switch(which){ case 0: return n*n+1; case 1: return n*n+n+41; case 2: return n*n+n+1; case 3: return n*n*n+2; } return 0; }
int main(int argc,char**argv){ int w=atoi(argv[1]); u64 X=atoll(argv[2]);
  u64 cn[6]={0}, cv[6]={0}; u64 step=X/1000;
  for(u64 n=1;n<=X;n++){ u64 v=f(w,n); if(mr(v)){ cn[n%6]++; cv[v%6]++; }
    if(n%step==0) printf("T %llu %llu %llu %llu %llu\n",n,cn[1],cn[5],cv[1],cv[5]); }
  printf("N"); for(int r=0;r<6;r++) printf(" %llu",cn[r]); printf("\nV"); for(int r=0;r<6;r++) printf(" %llu",cv[r]); printf("\n");
}

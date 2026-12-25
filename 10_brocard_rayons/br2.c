// Brocard des rayons : chaque marche ]p², q²[ (p, q premiers consécutifs, p >= 5)
// contient-elle au moins deux premiers 6k+1 et deux premiers 6k-1 ?
// Parcours depuis p² jusqu'à trouver 2+2 ; on note la part de la marche nécessaire.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static u64 mulm(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powm(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulm(r,a,m);a=mulm(a,a,m);e>>=1;}return r;}
static int mr(u64 n){ if(n<2)return 0; static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%sp[i]==0) return n==sp[i]; }
  u64 d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){ u64 x=powm(sp[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulm(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; }
  return 1; }
int main(int argc,char**argv){
  u64 P=argc>1?strtoull(argv[1],0,10):20000000ULL;
  uint8_t *c=calloc(P+100,1); for(u64 i=2;i*i<P+100;i++) if(!c[i]) for(u64 j=i*i;j<P+100;j+=i) c[j]=1;
  u64 p=5; double worst=0; u64 wp=0,wq=0; long nm=0, fails=0; double worsttw=0; u64 wtp=0;
  u64 chk=1000;
  for(u64 q=7;q<P;q++){ if(c[q]) continue;
    u64 a=p*p, b=q*q; int np=0,nm1=0; u64 n=a+1; while(n%6!=1 && n%6!=5) n++;
    u64 last=a;
    while(n<b && (np<2||nm1<2)){ if(mr(n)){ if(n%6==1){ if(np<2){np++; last=n;} } else { if(nm1<2){nm1++; last=n;} } } n+= (n%6==1)?4:2; }
    nm++;
    if(np<2||nm1<2){ fails++; printf("ECHEC p=%llu q=%llu (+%d, -%d)\n",(unsigned long long)p,(unsigned long long)q,np,nm1); }
    else { double f=(double)(last-a)/(double)(b-a); if(f>worst){worst=f;wp=p;wq=q;} if(q-p==2 && f>worsttw){worsttw=f;wtp=p;} }
    p=q;
    if(p>chk){ printf("p<%.0e marches %ld echecs %ld ; part maximale de marche necessaire %.3f (p=%llu,q=%llu) ; jumeaux %.3f (p=%llu)\n",(double)chk,nm,fails,worst,(unsigned long long)wp,(unsigned long long)wq,worsttw,(unsigned long long)wtp); fflush(stdout); chk*=10; worst=0; worsttw=0; }
  }
  printf("FIN p<%llu marches %ld echecs %ld ; pire part %.3f (p=%llu,q=%llu)\n",(unsigned long long)P,nm,fails,worst,(unsigned long long)wp,(unsigned long long)wq);
}

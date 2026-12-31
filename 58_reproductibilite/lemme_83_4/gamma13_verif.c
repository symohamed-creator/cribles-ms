/* Verification independante du lemme 83.4 (famille E_s : y^2 + xy + sy = x^3).
   Pour chaque premier q, calcule A_k = somme sur s != 0, 1/27 de tr Sym^k H^1(E_s), k = 1..6,
   par comptage de points (caractere quadratique), et a(E_inf) pour E_inf : y^2 + y = x^3.
   Sortie : q A1 A2 A3 A4 A5 A6 a_inf   (entiers exacts, __int128 pour les sommes) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static void pr128(__int128 v){ char b[64]; int i=63; b[i]=0; int neg=v<0; if(neg) v=-v; if(v==0) b[--i]='0'; while(v){ b[--i]='0'+(int)(v%10); v/=10;} if(neg) b[--i]='-'; printf("%s",b+i);}
static ll pw(ll a, ll e, ll m){ ll r=1; a%=m; if(a<0)a+=m; while(e){ if(e&1) r=r*a%m; a=a*a%m; e>>=1;} return r; }
int main(int argc,char**argv){
  int qmin=atoi(argv[1]), qmax=atoi(argv[2]);
  for(int q=qmin;q<=qmax;q++){
    int ip=1; for(int d=2;d*d<=q;d++) if(q%d==0){ip=0;break;} if(!ip||q<5) continue;
    signed char *chi=malloc(q); memset(chi,-1,q); chi[0]=0;
    for(ll x=1;x<q;x++) chi[(x*x)%q]=1;
    ll *c4=malloc(sizeof(ll)*q); for(ll x=0;x<q;x++) c4[x]=(4*((x*x%q)*x%q))%q;
    ll inv27=pw(27,q-2,q);
    __int128 A1=0,A2=0,A3=0,A4=0,A5=0,A6=0;
    for(ll s=1;s<q;s++){ if(s==inv27) continue;
      ll S=0; for(ll x=0;x<q;x++){ ll t=(x+s)%q; ll v=(t*t+c4[x])%q; S+=chi[v]; }
      ll a=-S; __int128 A=a, Q=q;
      __int128 t0=1,t1=A,t2=A*t1-Q*t0,t3=A*t2-Q*t1,t4=A*t3-Q*t2,t5=A*t4-Q*t3,t6=A*t5-Q*t4;
      A1+=t1; A2+=t2; A3+=t3; A4+=t4; A5+=t5; A6+=t6; }
    ll Sinf=0; for(ll x=0;x<q;x++){ ll v=(1+c4[x])%q; Sinf+=chi[v]; }
    printf("%d ",q); pr128(A1); printf(" "); pr128(A2); printf(" "); pr128(A3); printf(" "); pr128(A4); printf(" "); pr128(A5); printf(" "); pr128(A6); printf(" %lld\n",-Sinf);
    free(chi); free(c4);
  }
  return 0;
}

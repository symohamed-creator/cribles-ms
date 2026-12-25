// Familles k*2^n + s (s=+1 Proth, s=-1 Riesel), k impair dans [K0,K1], 1<=n<=N.
// Sortie par k : constante des colonnes ouvertes C (gardiens q<QC), nombre prevu, nombre compte.
// + : test de Proth (preuve) pour k<2^n ; - : premier probable (Fermat bases 3 et 5).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "gmpmini.h"
typedef unsigned long long u64;
#define LJ 5040
static u64 pw(u64 b,u64 e,u64 m){u64 r=1;b%=m;while(e){if(e&1)r=(__uint128_t)r*b%m;b=(__uint128_t)b*b%m;e>>=1;}return r;}
static int isp_small(u64 x){ if(x<2)return 0; for(u64 d=2;d*d<=x;d++) if(x%d==0) return 0; return 1;}
int main(int argc,char**argv){
  int s=atoi(argv[1]); long K0=atol(argv[2]),K1=atol(argv[3]); int N=atoi(argv[4]);
  int QC=100000, QS=10000;
  char*sv=calloc(QC+1,1); static int P[20000]; static int ORD[20000]; int np=0;
  for(int i=2;i*i<=QC;i++) if(!sv[i]) for(int j=i*i;j<=QC;j+=i) sv[j]=1;
  for(int q=3;q<=QC;q++) if(!sv[q]){ // ordre de 2 mod q
      u64 m=q-1, d=m; for(u64 f=2; f*f<=m; f++) if(m%f==0){ while(m%f==0) m/=f; while(d%f==0 && pw(2,d/f,q)==1) d/=f; }
      if(m>1) while(d%m==0 && pw(2,d/m,q)==1) d/=m;
      P[np]=q; ORD[np]=d; np++; }
  mpz_t T,E,A,R,Tm1; mpz_init(T);mpz_init(E);mpz_init(A);mpz_init(R);mpz_init(Tm1);
  for(long k=K0|1;k<=K1;k+=2){
    // constante des colonnes ouvertes, calculee conjointement sur Z/LJ pour les gardiens d'ordre divisant LJ
    static char hit[LJ]; for(int t=0;t<LJ;t++) hit[t]=0;
    double C=2.0, mS=1.0;
    for(int i=0;i<np;i++){ u64 q=P[i], d=ORD[i]; if(k%q==0) { C*=1.0/(1.0-1.0/q); continue; }
      u64 inv=pw(k,q-2,q); u64 x = (s==1)? (q-inv)%q : inv; /* 2^n = x */
      int e = pw(x,d,q)==1; /* x dans le sous-groupe <2> */
      if(LJ%d==0){ mS*=1.0-1.0/q; if(e){ u64 y=1; int n0=0; while(y!=x){y=y*2%q;n0++;} for(int t=n0;t<LJ;t+=d) hit[t]=1; } }
      else C*= (1.0 - (double)e/d)/(1.0-1.0/q); }
    int open=0; for(int t=0;t<LJ;t++) open+=!hit[t];
    C*= ((double)open/LJ)/mS;
    double prev=0; for(int n=1;n<=N;n++) prev += C/( n*log(2.0)+log((double)k) );
    // crible des petits gardiens
    char*dead=calloc(N+1,1);
    for(int i=0;i<np && P[i]<QS;i++){ u64 q=P[i]; u64 x=k%q; // x = k*2^n mod q
      for(int n=1;n<=N;n++){ x=x*2%q; u64 r=(x+q+s)%q; if(r==0){ // q divise; ne compter que si terme > q
          if(n>40 || (double)k*ldexp(1.0,n)+s > q+0.5) dead[n]=1; } } }
    int cnt=0; int first=-1;
    for(int n=1;n<=N;n++){ if(dead[n]) continue; int pr;
      if(n<=40 && k*ldexp(1.0,n)<4e12){ pr=isp_small((u64)k*(1ULL<<n)+s); }
      else { mpz_set_ui(T,k); mpz_mul_2exp(T,T,n); if(s==1) mpz_add_ui(T,T,1); else mpz_sub_ui(T,T,1);
        mpz_sub_ui(Tm1,T,1);
        if(s==1){ // Proth : k<2^n
          unsigned long a=3; for(;;a++){ mpz_set_ui(A,a); if(mpz_jacobi(A,T)==-1) break; }
          mpz_tdiv_q_2exp(E,Tm1,1); mpz_powm(R,A,E,T); pr = (mpz_cmp(R,Tm1)==0);
        } else { mpz_set_ui(A,3); mpz_powm(R,A,Tm1,T); pr=(mpz_cmp_ui(R,1)==0);
          if(pr){ mpz_set_ui(A,5); mpz_powm(R,A,Tm1,T); pr=(mpz_cmp_ui(R,1)==0);} } }
      if(pr){cnt++; if(first<0) first=n;} }
    printf("%ld %.5f %.3f %d %d\n",k,C,prev,cnt,first); fflush(stdout); free(dead);
  }
}

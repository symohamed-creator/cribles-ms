// Recouvrements des familles k*2^n+1 (s=+1) et k*2^n-1 (s=-1), k impair <= KMAX.
// Gardiens: premiers q < QMAX dont l'ordre de 2 divise L. Couverture sur Z/L.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#define L 720
#define W ((L+63)/64)
typedef unsigned long long u64;
static u64 pw(u64 b,u64 e,u64 m){u64 r=1;b%=m;while(e){if(e&1)r=(__uint128_t)r*b%m;b=(__uint128_t)b*b%m;e>>=1;}return r;}
int main(int argc,char**argv){
  long KMAX=atol(argv[1]); long QMAX=atol(argv[2]);
  char*sv=calloc(QMAX+1,1); int nq=0; static long Q[100000]; static int D[100000];
  for(long i=2;i*i<=QMAX;i++) if(!sv[i]) for(long j=i*i;j<=QMAX;j+=i) sv[j]=1;
  for(long q=3;q<=QMAX;q++) if(!sv[q] && pw(2,L,q)==1){int d=0;for(int t=1;t<=L;t++) if(L%t==0 && pw(2,t,q)==1){d=t;break;} Q[nq]=q;D[nq]=d;nq++;}
  fprintf(stderr,"%d gardiens d'ordre divisant %d sous %ld\n",nq,L,QMAX);
  long NK=(KMAX+1)/2; // k=2i+1
  for(int s=1;s>=-1;s-=2){
    u64*C=calloc((size_t)NK*W,8);
    for(int a=0;a<nq;a++){ long q=Q[a]; int d=D[a]; u64 inv2=(q+1)/2, t=1; // t=2^{-n}
      for(int n=0;n<d;n++){ long r = (s==1)? (q - (long)t)%q : (long)t; // k ≡ -2^{-n} (+) ou 2^{-n} (-)
        u64 m[W]; memset(m,0,sizeof m); for(int x=n;x<L;x+=d) m[x>>6]|=1ULL<<(x&63);
        // k impair ≡ r mod q : k = r + j q, choisir parité
        long k0=r; if(k0==0) k0=q; if(!(k0&1)) k0+=q; // impair
        for(long k=k0;k<=KMAX;k+=2*q){ u64*c=C+(size_t)(k>>1)*W; for(int w=0;w<W;w++) c[w]|=m[w]; }
        t=(u64)t*inv2%q; }
    }
    u64 full[W]; memset(full,0,sizeof full); for(int x=0;x<L;x++) full[x>>6]|=1ULL<<(x&63);
    for(long i=0;i<NK;i++){ u64*c=C+(size_t)i*W; int ok=1; for(int w=0;w<W;w++) if(c[w]!=full[w]){ok=0;break;}
      if(ok){ long k=2*i+1;
        int use[64],nu=0,ns[64]; long qs[64]; int ds[64];
        for(int a=0;a<nq;a++){ long q=Q[a]; int d=D[a]; u64 v=(s==1)?(q-1):1; u64 x=k%q;
          for(int n=0;n<d;n++){ if(x==v){ qs[nu]=q; ds[nu]=d; ns[nu]=n; use[nu]=1; nu++; break;} x=x*2%q; } }
        // rendre irredondant : retirer les plus grands gardiens tant que la couverture tient
        for(int j=nu-1;j>=0;j--){ use[j]=0; int cov=1; for(int x=0;x<L&&cov;x++){ int h=0; for(int i=0;i<nu;i++) if(use[i]&&x%ds[i]==ns[i]){h=1;break;} if(!h)cov=0; } if(!cov) use[j]=1; }
        // exception : un terme egal a son gardien (petit n)
        int exc=0; for(int i=0;i<nu;i++) if(use[i]) for(int n=1;n<=40;n++){ long double T=(long double)k*powl(2,n)+s; if(T==(long double)qs[i]) exc=1; }
        printf("%c %ld %s:",s==1?'+':'-',k,exc?"EXC":"");
        for(int i=0;i<nu;i++) if(use[i]) printf(" %ld[%d,%d]",qs[i],ds[i],ns[i]);
        printf("\n"); } }
    free(C);
  }
}

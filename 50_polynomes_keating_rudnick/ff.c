// Premiers de F_q[T] de degre 8 dans les intervalles de taille q^4 (h = 3) ; variance globale et locale
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int q;
static void dec(uint64_t idx,int d,int*c){for(int i=0;i<d;i++){c[i]=idx%q;idx/=q;} c[d]=1;}
static uint64_t enc(int*c,int d){uint64_t r=0;for(int i=d-1;i>=0;i--) r=r*q+c[i];return r;}
static uint64_t pw(int e){uint64_t r=1;while(e--)r*=q;return r;}
// irr[d] : liste des indices des irreductibles unitaires de degre d
uint64_t *irr[9]; uint64_t nirr[9];
static void mul(int*a,int da,int*b,int db,int*r){int dr=da+db;for(int i=0;i<=dr;i++)r[i]=0;for(int i=0;i<=da;i++)if(a[i])for(int j=0;j<=db;j++)r[i+j]=(r[i+j]+a[i]*b[j])%q;}
static char* sieve(int d){ uint64_t N=pw(d); char*comp=calloc(N,1); int a[9],b[9],r[17];
  for(int e=1;2*e<=d;e++) for(uint64_t i=0;i<nirr[e];i++){ dec(irr[e][i],e,a); uint64_t M=pw(d-e);
    for(uint64_t g=0;g<M;g++){ dec(g,d-e,b); mul(a,e,b,d-e,r); comp[enc(r,d)]=1; } }
  return comp; }
int main(int argc,char**argv){ q=atoi(argv[1]); int n=8;
  for(int d=1;d<=4;d++){ char*c=sieve(d); uint64_t N=pw(d); irr[d]=malloc(8*N); nirr[d]=0; for(uint64_t i=0;i<N;i++) if(!c[i]) irr[d][nirr[d]++]=i; free(c); }
  char*comp=sieve(n); uint64_t N=pw(n);
  // Lambda : 8 sur les irreductibles, deg P sur les puissances P^k
  uint8_t*L=calloc(N,1); uint64_t np=0; for(uint64_t i=0;i<N;i++) if(!comp[i]){L[i]=8;np++;}
  int a[9],r[17],t[17];
  for(int d=1;d<=4;d++) if(8%d==0) for(uint64_t i=0;i<nirr[d];i++){ dec(irr[d][i],d,a); int k=8/d; int cur[17]; memcpy(cur,a,sizeof(int)*(d+1)); int dc=d;
      for(int s=1;s<k;s++){ mul(cur,dc,a,d,t); dc+=d; memcpy(cur,t,sizeof(int)*(dc+1)); } L[enc(cur,8)]=d; }
  // intervalles : coefficients c4..c7 fixes ; indice = idx / q^4
  uint64_t Q4=pw(4), nint=pw(4); double mean=(double)Q4;
  double *psi=calloc(nint,sizeof(double));
  for(uint64_t i=0;i<N;i++) psi[i/Q4]+=L[i];
  double var=0, mn=1e18; for(uint64_t k=0;k<nint;k++){ double dv=psi[k]-mean; var+=dv*dv; if(psi[k]<mn) mn=psi[k]; } var/=nint;
  double lm[3],lM[3];
  for(int H=4;H<=6;H++){ uint64_t per=pw(H-3), ncl=nint/per; double lo=1e18,hi=-1e18;
    for(uint64_t c=0;c<ncl;c++){ double v=0; for(uint64_t k=c*per;k<(c+1)*per;k++){ double dv=psi[k]-mean; v+=dv*dv; } v/=per*mean; if(v<lo)lo=v; if(v>hi)hi=v; }
    lm[H-4]=lo; lM[H-4]=hi; }
  double lmin=lm[2],lmax=lM[2];
  printf("q=%d Var/q^4=%.4f | H=4 [%.3f,%.3f] H=5 [%.3f,%.3f] H=6 [%.3f,%.3f] | min Psi/q^4=%.3f\n",q,var/mean,lm[0],lM[0],lm[1],lM[1],lm[2],lM[2],mn/mean);
}

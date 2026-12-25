/* LISEZMOI : règle du gardien pour Sophie Germain, comparée aux jumeaux.
   T(H) = (1/H) Σ_{0<|h|<H, h≡±c (N)} (H−|h|)(R(h) − 1), R = quotient des séries singulières (quadruplet / carré du couple), privées des p | N.
   Jumeaux : formes n, n+2, n+h, n+h+2 ; coïncidences p|h (ν=2), p|h∓2 (ν=3).
   Sophie Germain : formes n, 2n+1, n+h, 2n+2h+1 ; coïncidences p|h (ν=2), p|2h∓1 (ν=3).
   usage : sgtw N c Hmax */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int *spf;
static int addp(long y,long N,long*ps,int np){ while(y>1){ long p=spf[y]; while(y%p==0) y/=p; if(N%p==0) continue; int d=0; for(int i=0;i<np;i++) if(ps[i]==p) d=1; if(!d) ps[np++]=p; } return np; }
int main(int ac,char**av){ long N=atol(av[1]),c=atol(av[2]),HM=atol(av[3]); long L=2*HM+4, Z=200000000;
  spf=calloc(L+1,sizeof(int)); for(long i=2;i<=L;i++) if(!spf[i]) for(long j=i;j<=L;j+=i) if(!spf[j]) spf[j]=i;
  char *cmp=calloc(Z+1,1); long double lc=0; for(long p=2;p<=Z;p++){ if(cmp[p]) continue; for(long j=p*p;j<=Z;j+=p) cmp[j]=1; if(N%p==0) continue; lc+=log1pl(-4.0L/p)-2*log1pl(-2.0L/p); }
  lc-=4.0L/(Z*logl((long double)Z)); long double C=expl(lc);
  long double A0=0,A1=0,B0=0,B1=0; double Hn=1000;
  for(long x=1;x<HM;x++){ long r=x%N; int mult=(r==c%N)+(r==(N-c%N)%N); if(!mult) continue;
    long ps[64]; int np;
    /* jumeaux */
    np=0; np=addp(x,N,ps,np); if(x>2) np=addp(x-2,N,ps,np); np=addp(x+2,N,ps,np);
    long double R=C; for(int i=0;i<np;i++){ long p=ps[i]; double nu=4; if(x%p==0) nu=2; else if((x-2)%p==0||(x+2)%p==0) nu=3; R*=(1-nu/p)/(1-4.0L/p); }
    A0+=mult*(R-1); A1+=mult*(long double)x*(R-1);
    /* Sophie Germain */
    np=0; np=addp(x,N,ps,np); np=addp(2*x-1,N,ps,np); np=addp(2*x+1,N,ps,np);
    R=C; for(int i=0;i<np;i++){ long p=ps[i]; double nu=4; if(x%p==0) nu=2; else if((2*x-1)%p==0||(2*x+1)%p==0) nu=3; R*=(1-nu/p)/(1-4.0L/p); }
    B0+=mult*(R-1); B1+=mult*(long double)x*(R-1);
    if(x+1>=Hn){ long double H=x+1; printf("%.0Lf  jum %.5Lf  SG %.5Lf  diff %.5Lf\n",H,(H*A0-A1)/H,(H*B0-B1)/H,((H*B0-B1)-(H*A0-A1))/H); Hn*=sqrt(10); } }
  return 0; }

/* LISEZMOI : mesure de la règle du gardien sur les vrais couples, MS-30, blocs de 9 720.
   Sophie Germain (n, 2n+1), colonnes 11, 23, 29 ; jumeaux (n, n+2), colonnes 11, 17, 29.
   Sortie par lot : sommes de (Xa−μa)(Xb−μb) et de μa·τ. usage : mes A B nlots */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define H 9720L
int main(int ac,char**av){ long A=atol(av[1]),B=atol(av[2]); int NL=atoi(av[3]);
  A=(A/H)*H; B=(B/H)*H; long SEG=H*1000;
  long lim=(long)sqrt(2.0*B+3)+2; char *c=calloc(lim+1,1); long *bp=malloc(sizeof(long)*lim); int nb=0;
  for(long i=2;i<=lim;i++){ if(c[i]) continue; bp[nb++]=i; for(long j=i*i;j<=lim;j+=i) c[j]=1; }
  unsigned char *w1=malloc(SEG+4), *w2=malloc(2*SEG+4);
  const double CN=0.938896804759992, rho2=(30.0/8)*(30.0/8);
  int colS[3]={11,23,29}, colJ[3]={11,17,29};
  long nblk=(B-A)/H, perlot=nblk/NL+1;
  static double R[2][64][16]; /* par lot : S01 S02 S12 d0 d1 d2 mu mu2 mutau d0mu d1mu d2mu v0 v1 v2 */
  long blk=0;
  for(long s0=A;s0<B;s0+=SEG){ long s1=s0+SEG; if(s1>B) s1=B;
    /* w1 : n in [s0, s1+2] ; w2 : m in [2 s0, 2 s1 + 2] */
    long L1=s1-s0+3, L2=2*(s1-s0)+3; memset(w1,1,L1); memset(w2,1,L2);
    for(int k=0;k<nb;k++){ long p=bp[k];
      long st=((s0+p-1)/p)*p; if(st<p*p) st=p*p; for(long j=st;j<s0+L1;j+=p) w1[j-s0]=0;
      long b2=2*s0; st=((b2+p-1)/p)*p; if(st<p*p) st=p*p; for(long j=st;j<b2+L2;j+=p) w2[j-b2]=0; }
    for(long t0=s0;t0<s1;t0+=H,blk++){ int lot=blk/perlot; double mid=t0+H/2.0;
      double tauS=rho2*CN/(log(mid)*log(2*mid+1)), tauJ=rho2*CN/(log(mid)*log(mid+2));
      double muS=(H/30.0)*tauS, muJ=(H/30.0)*tauJ; int XS[3]={0},XJ[3]={0};
      for(long n=t0+1;n<=t0+H;n++){ int r=n%30;
        for(int a=0;a<3;a++){ if(r==colS[a] && w1[n-s0] && w2[2*n+1-2*s0]) XS[a]++; if(r==colJ[a] && w1[n-s0] && w1[n+2-s0]) XJ[a]++; } }
      for(int f=0;f<2;f++){ double mu=f?muJ:muS, tau=f?tauJ:tauS; int *X=f?XJ:XS; double d[3]; for(int a=0;a<3;a++) d[a]=X[a]-mu;
        double *r=R[f][lot]; r[0]+=d[0]*d[1]; r[1]+=d[0]*d[2]; r[2]+=d[1]*d[2]; for(int a=0;a<3;a++){ r[3+a]+=d[a]; r[9+a]+=d[a]*mu; r[12+a]+=d[a]*d[a]; } r[6]+=mu; r[7]+=mu*mu; r[8]+=mu*tau; } } }
  for(int l=0;l<NL;l++) for(int f=0;f<2;f++){ printf("%d %s",l,f?"J":"SG"); for(int k=0;k<15;k++) printf(" %.9g",R[f][l][k]); printf("\n"); }
}

/* Queue des grands couples (d2, d3) dans le reste V(H) des jumeaux.
   Terme centré d'un couple : C4 g(d2) g(d3) [A(h) 1[d2 | h−2] 1[d3 | h+2] − <A>/(D ∏_{p|D}(1 + 2/(p(p−4))))],
   g(d) = ∏ 1/(p − 4), A(h) = ∏_{p|h} (1 − 2/p)/(1 − 4/p), produits sur p ∤ N, D = d2 d3.
   V_Y(H) = (1/H) Σ_{h ≡ ±c (N)} (H − |h|) Σ_{(d2,d3) ≠ (1,1), D ≤ Y} terme centré.  usage : queue N c H */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int *spf; static long N;
static int divs(long x,long *d,double *w){ /* diviseurs sans facteur carré premiers avec N, poids g */
  long ps[32]; int np=0; while(x>1){ long p=spf[x]; while(x%p==0) x/=p; if(N%p) ps[np++]=p; }
  int n=1; d[0]=1; w[0]=1; for(int i=0;i<np;i++){ int m=n; for(int j=0;j<m;j++){ d[n]=d[j]*ps[i]; w[n]=w[j]/(ps[i]-4.0); n++; } } return n; }
int main(int ac,char**av){ N=atol(av[1]); long c=atol(av[2]), H=atol(av[3]); long L=H+4;
  spf=calloc(L+1,sizeof(int)); for(long i=2;i<=L;i++) if(!spf[i]) for(long j=i;j<=L;j+=i) if(!spf[j]) spf[j]=i;
  long double lc=0,lm=0; for(long p=3;p<=L;p++){ if(spf[p]!=p||N%p==0) continue; lc+=log1pl(-4.0L/p)-2*log1pl(-2.0L/p); lm+=log1pl(2.0L/((long double)p*(p-4))); }
  { long double lL=logl((long double)L); lc+=-4.0L/(L*lL)*(1-1/lL); lm+=2.0L/(L*lL)*(1-1/lL); }
  long double C4=expl(lc), mA=expl(lm);
  double Ys[]={1e1,1e2,1e3,1e4,1e5,1e6,1e8,1e15}; int nY=8; long double acc[8]={0}, accm[8]={0};
  /* partie « observée » : Σ (H−|h|) C4 A(h) Σ g g 1[...] sur les h ; partie « moyenne » : Σ_D C4 g g <A>/(D ∏) × Σ (H−|h|) */
  long d2[4096],d3[4096]; double w2[4096],w3[4096];
  long double Wsum=0;
  for(long x=1;x<H;x++){ long r=x%N; if(r!=c%N && r!=(N-c%N)%N) continue; int mult=(r==c%N)+(r==(N-c%N)%N);
    long double wt=(long double)mult*(H-x); Wsum+=wt;
    long double A=1; { long y=x; while(y>1){ long p=spf[y]; while(y%p==0) y/=p; if(N%p) A*=(1-2.0L/p)/(1-4.0L/p); } }
    int n2=divs(x-2>0?x-2:1,d2,w2), n3=divs(x+2,d3,w3);
    for(int i=0;i<n2;i++) for(int j=0;j<n3;j++){ if(d2[i]==1&&d3[j]==1) continue; double D=(double)d2[i]*d3[j];
      long double t=wt*C4*A*w2[i]*w3[j]; for(int k=0;k<nY;k++) if(D<=Ys[k]) acc[k]+=t; } }
  /* moyennes : Σ sur tous les couples (d2,d3) ≠ (1,1) de D ≤ Y de g g/(D ∏(1+2/(p(p−4)))), par crible multiplicatif */
  long Dmax=10000000; double *m1=calloc(Dmax+1,sizeof(double)); /* m1[D] = Σ_{d2 d3 = D} g g/(D ∏) = 2^{ω(D)} ∏ 1/((p−4) p (1+2/(p(p−4)))) */
  for(long D=1;D<=Dmax;D++){ long y=D; double v=1; int ok=1; while(y>1){ long p=spf[y>L?1:y]; if(y>L){ok=0;break;} int e=0; while(y%p==0){y/=p;e++;} if(e>1||N%p==0){ok=0;break;} v*=2.0/((p-4.0)*p*(1+2.0/(p*(p-4.0)))); } m1[D]=ok?v:0; }
  long double tot=0; for(long D=2;D<=Dmax;D++) tot+=m1[D];
  long double full=1.0L/(C4*mA)-1; /* somme complète, identité exacte */
  for(int k=0;k<nY;k++){ long double s=0; for(long D=2;D<=Dmax && D<=Ys[k];D++) s+=m1[D]; if(Ys[k]>Dmax) s=full; accm[k]=C4*mA*s*Wsum; }
  for(int k=0;k<nY;k++) printf("Y=%.0e  V_Y(H)=%+.6Lf\n",Ys[k],(acc[k]-accm[k])/H);
  printf("(somme des moyennes tronquée à 10^7 : %.8Lf ; complète : %.8Lf)\n",tot,full);
  return 0; }

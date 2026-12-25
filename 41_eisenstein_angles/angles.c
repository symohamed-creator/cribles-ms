/* Brocard angulaire : angles des premiers d'Eisenstein dans l'anneau de la marche p < |z| < q.
   Domaine replie [0,30] degres (unites et conjugaison). Ecart angulaire maximal sur le cercle (periode 60). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
int cmp(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return x<y?-1:x>y;}
int main(int c,char**v){ long P=atol(v[1]); long N=(P+200)*(P+200); char*cp=calloc(N+1,1);
 for(long i=2;i*i<=N;i++) if(!cp[i]) for(long j=i*i;j<=N;j+=i)cp[j]=1;
 long *pr=malloc(sizeof(long)*(P+300)); int np=0; for(long i=5;i<=P+150;i++) if(!cp[i]) pr[np++]=i;
 double *th=malloc(sizeof(double)*4000000); double worst=0; long pw=0; double sumr=0; int cnt=0; int kmin=1<<30; long pk=0;
 double wt=0; long pwt=0;
 printf("   p        N+   ecart max (deg)  ecart/(60 ln 2N / 2N)\n");
 for(int i=0;i+1<np && pr[i]<=P;i++){ long p=pr[i],q=pr[i+1]; long lo=p*p,hi=q*q; int n=0;
  for(long b=0; 3*b*b<=hi; b++){ /* a >= 2b, a^2+ab+b^2 in (lo,hi) */
    double disc_lo=4.0*lo-3.0*b*b, disc_hi=4.0*hi-3.0*b*b; long a0=(long)floor((-b+sqrt(disc_lo>0?disc_lo:0))/2)-1; if(a0<b)a0=b;
    for(long a=a0;;a++){ long nn=a*a+a*b+b*b; if(nn>=hi)break; if(nn<=lo)continue; if(cp[nn])continue;
      double t=atan2(b*sqrt(3.0)/2,a+b/2.0)*180/M_PI; th[n++]=t; } }
  qsort(th,n,sizeof(double),cmp); double g=2*th[0]; if(2*(30-th[n-1])>g)g=2*(30-th[n-1]);
  for(int k=1;k<n;k++) if(th[k]-th[k-1]>g)g=th[k]-th[k-1];
  double ex=60.0*log(2.0*n)/(2.0*n); double r=g/ex; sumr+=r; cnt++;
  if(r>worst){worst=r;pw=p;} int K=(int)floor(60.0/g); if(K<kmin){kmin=K;pk=p;}
  if(q-p==2 && r>wt){wt=r;pwt=p;}
  if(p==41||p==101||p==1009||p==5003||p==9973) printf(" %6ld %7d   %8.4f        %.3f\n",p,n,g,r);
 }
 printf(" marches %d (p<=%ld) : rapport moyen %.3f, pire %.3f (p=%ld), pire jumelle %.3f (p=%ld)\n",cnt,P,sumr/cnt,worst,pw,wt,pwt);
 printf(" plus petit K tel que les K secteurs de 60/K degres soient tous non vides : %d (p=%ld)\n",kmin,pk);
}

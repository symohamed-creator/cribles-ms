/* Covariances des comptes de premiers entre colonnes du MS-30, blocs de H entiers (H multiple de 30, sans facteur premier
   autre que 2, 3, 5), paquets de NB blocs à moyennes locales (comptes centrés sur une fenêtre courte).
   Sortie, par m = 30/pgcd(b-a,30) : moyenne de cov/(mu*lambda), lambda = 8 mu/H, à comparer à (30/8)(F(H)+E)/H.
   usage : cov30 x0 x1 H NB */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
int main(int ac,char**av){ double X0=atof(av[1]),X1=atof(av[2]); long H=atol(av[3]),NB=atol(av[4]); int cls[8]={1,7,11,13,17,19,23,29};
  int64_t x0=((int64_t)X0/30)*30,x1=(int64_t)X1; long sq=(long)sqrt((double)x1)+2; char*cp=calloc(sq+1,1); long np=0; int*pl=malloc((sq/2+10)*sizeof(int));
  for(long i=2;i<=sq;i++)if(!cp[i]){ if(i>5)pl[np++]=i; for(long j=i*i;j<=sq;j+=i)cp[j]=1; }
  long CH=H*NB; char*sv=malloc(CH); int*cnt=malloc(NB*8*sizeof(int)); double S[4]={0},S2[4]={0}; long nch=0; int grp[8][8];
  for(int i=0;i<8;i++)for(int j=0;j<8;j++){ int d=abs(cls[j]-cls[i]); grp[i][j]= d%30==0?-1:(d%10==0?0:(d%6==0?1:2)); }
  for(int64_t base=x0;base+CH<=x1;base+=CH){ memset(sv,1,CH);
    for(long j=0;j<np;j++){ long p=pl[j]; if((int64_t)p*p>=base+CH)break; int64_t st=((base+p-1)/p)*p; if(st<(int64_t)p*p)st=(int64_t)p*p; for(int64_t v=st-base;v<CH;v+=p)sv[v]=0; }
    double m[8]={0}; for(long b=0;b<NB;b++){ char*s=sv+b*H; int c[8]={0}; for(long t=0;t<H;t+=30)for(int i=0;i<8;i++)c[i]+=s[t+cls[i]]; for(int i=0;i<8;i++){cnt[b*8+i]=c[i]; m[i]+=c[i];} }
    double mu=0; for(int i=0;i<8;i++){m[i]/=NB; mu+=m[i]/8;} double cv[8][8]={{0}};
    for(long b=0;b<NB;b++){ double d[8]; for(int i=0;i<8;i++)d[i]=cnt[b*8+i]-m[i]; for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)cv[i][j]+=d[i]*d[j]; }
    double g[3]={0}; int ng[3]={0}; for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){ int k=grp[i][j]; g[k]+=cv[i][j]/(NB-1)/mu*(H/(8*mu)); ng[k]++; }
    for(int k=0;k<3;k++){ double u=g[k]/ng[k]; S[k]+=u; S2[k]+=u*u; } nch++; }
  const char*nm[3]={"m=3","m=5","m=15"}; for(int k=0;k<3;k++){ double a=S[k]/nch; printf("H=%ld %s  %.5f +- %.5f  (%ld paquets)\n",H,nm[k],a,sqrt((S2[k]/nch-a*a)/(nch-1)),nch); } return 0; }

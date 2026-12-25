/* Troisieme cumulant entre trois colonnes distinctes du MS-30, sur les vrais premiers.
   Blocs de H entiers (H multiple de 30), paquets de NB blocs avec moyennes locales.
   Sortie : pour chaque triplet i<j<k, moyenne et erreur de (kappa3/moyenne)*ln^2 x ; idem covariance*ln x.
   usage: cum3 x0 x1 H NB */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static const int cls[8]={1,7,11,13,17,19,23,29};
int main(int ac,char**av){ double X0=atof(av[1]),X1=atof(av[2]); long H=atol(av[3]),NB=atol(av[4]);
  int64_t x0=((int64_t)X0/30)*30, x1=(int64_t)X1; int idx[30]; for(int i=0;i<30;i++)idx[i]=-1; for(int i=0;i<8;i++)idx[cls[i]]=i;
  long sq=(long)sqrt((double)x1)+2; char*cp=calloc(sq+1,1); long np=0; int*pl=malloc((sq/2+10)*sizeof(int));
  for(long p=2;p<=sq;p++) if(!cp[p]){ if(p>5)pl[np++]=p; for(long j=p*p;j<=sq;j+=p)cp[j]=1; }
  long CH=H*NB; /* un paquet = NB blocs */ char*sv=malloc(CH);
  static double S3[8][8][8],E3[8][8][8],S2[8][8],E2[8][8]; long nch=0;
  int *cnt=malloc(NB*8*sizeof(int));
  for(int64_t base=x0; base+CH<=x1; base+=CH){ memset(sv,1,CH);
    for(long j=0;j<np;j++){ long p=pl[j]; if((int64_t)p*p>=base+CH)break; int64_t st=((base+p-1)/p)*p; if(st<(int64_t)p*p)st=(int64_t)p*p; for(int64_t v=st-base;v<CH;v+=p)sv[v]=0; }
    memset(cnt,0,NB*8*sizeof(int));
    for(long b=0;b<NB;b++){ char*s=sv+b*H; int*c=cnt+b*8; for(long t=0;t<H;t+=30) for(int i=0;i<8;i++) c[i]+=s[t+cls[i]]; }
    double m[8]={0}; for(long b=0;b<NB;b++)for(int i=0;i<8;i++)m[i]+=cnt[b*8+i]; for(int i=0;i<8;i++)m[i]/=NB;
    static double c2[8][8],c3[8][8][8]; memset(c2,0,sizeof c2); memset(c3,0,sizeof c3);
    for(long b=0;b<NB;b++){ double d[8]; for(int i=0;i<8;i++)d[i]=cnt[b*8+i]-m[i];
      for(int i=0;i<8;i++)for(int j=i;j<8;j++){ double dd=d[i]*d[j]; c2[i][j]+=dd; for(int k=j;k<8;k++)c3[i][j][k]+=dd*d[k]; } }
    double mu=0; for(int i=0;i<8;i++)mu+=m[i]; mu/=8; double lx=H/(8.0*mu); /* 1/lambda mesure */
    double n=NB, f2=1.0/(n-1), f3=n/((n-1)*(n-2));
    for(int i=0;i<8;i++)for(int j=i;j<8;j++){ double v=c2[i][j]*f2/mu*lx; S2[i][j]+=v;E2[i][j]+=v*v;
      for(int k=j;k<8;k++){ double u=c3[i][j][k]*f3/mu*lx*lx; S3[i][j][k]+=u;E3[i][j][k]+=u*u; } }
    nch++; }
  printf("paquets %ld\n",nch);
  for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){ double a=S2[i][j]/nch; printf("C %d %d %.6f %.6f\n",cls[i],cls[j],a,sqrt((E2[i][j]/nch-a*a)/nch)); }
  for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++){ double a=S3[i][j][k]/nch; printf("T %d %d %d %.6f %.6f\n",cls[i],cls[j],cls[k],a,sqrt((E3[i][j][k]/nch-a*a)/nch)); }
}

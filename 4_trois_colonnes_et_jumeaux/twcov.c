/* Covariance entre colonnes ouvertes des jumeaux (n, n+2 premiers, n = 11, 17, 29 mod 30), vrais premiers.
   Blocs de H entiers, paquets de NB blocs a moyennes locales. Sortie : moyenne de cov/(mu*tau), tau = densite
   mesuree des jumeaux dans une colonne ouverte (= mu*30/H). A comparer a J(H).  usage: twcov x0 x1 H NB */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static const int cls[3]={11,17,29};
int main(int ac,char**av){ double X0=atof(av[1]),X1=atof(av[2]); long H=atol(av[3]),NB=atol(av[4]);
  int64_t x0=((int64_t)X0/30)*30, x1=(int64_t)X1;
  long sq=(long)sqrt((double)x1)+2; char*cp=calloc(sq+1,1); long np=0; int*pl=malloc((sq/2+10)*sizeof(int));
  for(long p=2;p<=sq;p++) if(!cp[p]){ if(p>5)pl[np++]=p; for(long j=p*p;j<=sq;j+=p)cp[j]=1; }
  long CH=H*NB; char*sv=malloc(CH+32); double S[3][3]={{0}},E[3][3]={{0}},St=0; long nch=0; int*cnt=malloc(NB*3*sizeof(int));
  for(int64_t base=x0; base+CH+32<=x1; base+=CH){ memset(sv,1,CH+32);
    for(long j=0;j<np;j++){ long p=pl[j]; if((int64_t)p*p>=base+CH+32)break; int64_t st=((base+p-1)/p)*p; if(st<(int64_t)p*p)st=(int64_t)p*p; for(int64_t v=st-base;v<CH+32;v+=p)sv[v]=0; }
    memset(cnt,0,NB*3*sizeof(int));
    for(long b=0;b<NB;b++){ char*s=sv+b*H; int*c=cnt+b*3; for(long t=0;t<H;t+=30) for(int i=0;i<3;i++) c[i]+=s[t+cls[i]]&s[t+cls[i]+2]; }
    double m[3]={0}; for(long b=0;b<NB;b++)for(int i=0;i<3;i++)m[i]+=cnt[b*3+i]; for(int i=0;i<3;i++)m[i]/=NB;
    double c2[3][3]={{0}}; for(long b=0;b<NB;b++){ double d[3]; for(int i=0;i<3;i++)d[i]=cnt[b*3+i]-m[i]; for(int i=0;i<3;i++)for(int j=i;j<3;j++)c2[i][j]+=d[i]*d[j]; }
    double mu=(m[0]+m[1]+m[2])/3, tau=mu*30.0/H; St+=tau;
    for(int i=0;i<3;i++)for(int j=i;j<3;j++){ double v=c2[i][j]/(NB-1)/mu/tau; S[i][j]+=v;E[i][j]+=v*v; }
    nch++; }
  printf("paquets %ld  tau moyen %.6f\n",nch,St/nch);
  for(int i=0;i<3;i++)for(int j=i;j<3;j++){ double a=S[i][j]/nch; printf("%d %d  %.5f +- %.5f\n",cls[i],cls[j],a,sqrt((E[i][j]/nch-a*a)/nch)); }
}

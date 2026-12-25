/* Troisieme cumulant entre trois colonnes de la roue N = 6q, de meme reste modulo 6, sur les vrais premiers.
   Blocs de M tours (H = M*N), paquets de NB blocs a moyennes locales.
   Sortie : pour chaque triplet a<b<c, moyenne et erreur de kappa3/(mu*lambda^2), lambda = densite mesuree.
   usage: cumq q x0 x1 M NB */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
int main(int ac,char**av){ int q=atoi(av[1]); double X0=atof(av[2]),X1=atof(av[3]); long M=atol(av[4]),NB=atol(av[5]);
  int N=6*q, cls[64], nc=0; for(int r=1;r<N;r++) if(r%2&&r%3&&r%q) cls[nc++]=r;
  int T[2000][3], nt=0; for(int i=0;i<nc;i++)for(int j=i+1;j<nc;j++)for(int k=j+1;k<nc;k++) if(cls[i]%6==cls[j]%6&&cls[j]%6==cls[k]%6){T[nt][0]=i;T[nt][1]=j;T[nt][2]=k;nt++;}
  long H=M*N; int64_t x0=((int64_t)X0/N)*N, x1=(int64_t)X1;
  long sq=(long)sqrt((double)x1)+2; char*cp=calloc(sq+1,1); long np=0; int*pl=malloc((sq/2+10)*sizeof(int));
  for(long p=2;p<=sq;p++) if(!cp[p]){ if(p>3)pl[np++]=p; for(long j=p*p;j<=sq;j+=p)cp[j]=1; }
  long CH=H*NB; char*sv=malloc(CH); double *S=calloc(nt,sizeof(double)),*E=calloc(nt,sizeof(double)),*c3=malloc(nt*sizeof(double)); long nch=0;
  int*cnt=malloc(NB*nc*sizeof(int));
  for(int64_t base=x0; base+CH<=x1; base+=CH){ memset(sv,1,CH);
    for(long j=0;j<np;j++){ long p=pl[j]; if((int64_t)p*p>=base+CH)break; int64_t st=((base+p-1)/p)*p; if(st<(int64_t)p*p)st=(int64_t)p*p; for(int64_t v=st-base;v<CH;v+=p)sv[v]=0; }
    memset(cnt,0,NB*nc*sizeof(int));
    for(long b=0;b<NB;b++){ char*s=sv+b*H; int*c=cnt+b*nc; for(long t=0;t<H;t+=N) for(int i=0;i<nc;i++) c[i]+=s[t+cls[i]]; }
    double m[64]={0}; for(long b=0;b<NB;b++)for(int i=0;i<nc;i++)m[i]+=cnt[b*nc+i]; double mu=0; for(int i=0;i<nc;i++){m[i]/=NB;mu+=m[i];} mu/=nc;
    memset(c3,0,nt*sizeof(double));
    for(long b=0;b<NB;b++){ double d[64]; for(int i=0;i<nc;i++)d[i]=cnt[b*nc+i]-m[i]; for(int t=0;t<nt;t++)c3[t]+=d[T[t][0]]*d[T[t][1]]*d[T[t][2]]; }
    double il=H/(2.0*(q-1)*mu), n=NB, f3=n/((n-1)*(n-2));
    for(int t=0;t<nt;t++){ double u=c3[t]*f3/mu*il*il; S[t]+=u;E[t]+=u*u; }
    nch++; }
  printf("paquets %ld triplets %d\n",nch,nt);
  for(int t=0;t<nt;t++){ double a=S[t]/nch; printf("%d %d %d %.6f %.6f\n",cls[T[t][0]],cls[T[t][1]],cls[T[t][2]],a,sqrt((E[t]/nch-a*a)/nch)); }
}

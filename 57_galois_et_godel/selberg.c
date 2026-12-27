/* selberg.c — les deux mondes de Selberg, encart IX.
   lambda(n) = (-1)^Omega(n) par crible linéaire jusqu'à X ; L(y) = somme des lambda(n), n <= y.
   Données de crible des deux mondes a(n) = 1 + lambda(n) et a(n) = 1 - lambda(n) :
   A_d = somme des a(n) sur les multiples de d jusqu'à X = floor(X/d) +- lambda(d) L(floor(X/d)).
   Usage : ./selberg X D   (d sans facteur carré jusqu'à D)  */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef struct { long y; long d; } Q;
static int cmpq(const void*a,const void*b){ long u=((Q*)a)->y, v=((Q*)b)->y; return (u>v)-(u<v); }
int main(int argc,char**argv){
  long X = argc>1? atol(argv[1]) : 100000000L; long Dm = argc>2? atol(argv[2]) : 10000;
  signed char *lam = malloc(X+1); int *pr = malloc(sizeof(int)*(X/10+1000)); long np=0;
  char *mark = calloc(X+1,1);           /* 0 : premier ou non vu */
  lam[1]=1;
  for(long i=2;i<=X;i++){
    if(!mark[i]){ pr[np++]=i; lam[i]=-1; }
    for(long j=0;j<np && i*(long)pr[j]<=X;j++){
      long m=i*(long)pr[j]; mark[m]=1; lam[m]=-lam[i];
      if(i%pr[j]==0) break;
    }
  }
  free(mark);
  /* requêtes : y = X/d pour d sans facteur carré <= Dm, et quelques puissances de 10 */
  Q *q = malloc(sizeof(Q)*(Dm+64)); long nq=0;
  for(long d=1; d<=Dm; d++){
    long t=d, sf=1; for(long p=2;p*p<=t;p++){ if(t%p==0){ t/=p; if(t%p==0){ sf=0; break; } } }
    if(sf){ q[nq].y=X/d; q[nq].d=d; nq++; }
  }
  for(long z=10; z<=X; z*=10){ q[nq].y=z; q[nq].d=-z; nq++; }
  qsort(q,nq,sizeof(Q),cmpq);
  long *Lq = malloc(sizeof(long)*nq);
  long L=0, j=0;
  for(long n=1;n<=X && j<nq;n++){ L+=lam[n]; while(j<nq && q[j].y==n){ Lq[j]=L; j++; } }
  printf("X %ld D %ld pi(X) %ld\n", X, Dm, np);
  for(long i=0;i<nq;i++) if(q[i].d<0) printf("L %ld %ld\n", -q[i].d, Lq[i]);
  double maxp=0, maxm=0; long dmaxp=0, dmaxm=0, nsf=0;
  for(long i=0;i<nq;i++){ long d=q[i].d; if(d<=0) continue; nsf++;
    double base=(double)X/d; long Af=X/d;
    double Ap = Af + lam[d]*Lq[i], Am = Af - lam[d]*Lq[i];
    double ep=fabs(Ap/base-1), em=fabs(Am/base-1);
    if(ep>maxp){maxp=ep; dmaxp=d;} if(em>maxm){maxm=em; dmaxm=d;}
    if(d==1||d==2||d==3||d==5||d==6||d==7||d==30||d==210||d==2310)
      printf("A d %ld X/d %.3f plus %.0f moins %.0f lambda %d L %ld\n", d, base, Ap, Am, lam[d], Lq[i]);
  }
  printf("MAXDEV nsf %ld plus %.3e (d=%ld) moins %.3e (d=%ld)\n", nsf, maxp, dmaxp, maxm, dmaxm);
  printf("PREMIERS monde_plus 0 monde_moins %ld\n", 2*np);
  return 0;
}

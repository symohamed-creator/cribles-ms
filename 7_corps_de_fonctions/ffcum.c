/* Loi de Legendre dans F_q[x] : troisième cumulant des irréductibles unitaires de degré n entre trois classes
   modulo un irréductible P, dans les « intervalles » {f0 + g : deg g < h}. Comptes exacts (énumération complète).
   usage : ffcum q n h P0 P1 ... Pk-1   (P unitaire de degré k, coefficients du bas vers le haut, sans le 1 de tête) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int q,n;
static long ipow(int b,int e){ long r=1; while(e--) r*=b; return r; }
/* drapeaux d'irréductibilité pour les unitaires de degré d, indice = sum c_i q^i (i<d) */
static unsigned char *irr[64];
static void decode(long idx,int d,int*c){ for(int i=0;i<d;i++){ c[i]=idx%q; idx/=q; } c[d]=1; }
static long encode(const int*c,int d){ long r=0; for(int i=d-1;i>=0;i--) r=r*q+c[i]; return r; }
static void sieve(int d){
  long N=ipow(q,d); irr[d]=malloc(N); memset(irr[d],1,N);
  if(d==1) return;
  int g[64],h[64],p[64];
  for(int a=1;a<=d/2;a++){ long Na=ipow(q,a), Nb=ipow(q,d-a);
    for(long ga=0;ga<Na;ga++){ if(!irr[a][ga]) continue; decode(ga,a,g);
      for(long hb=0;hb<Nb;hb++){ decode(hb,d-a,h); for(int i=0;i<=d;i++)p[i]=0;
        for(int i=0;i<=a;i++) if(g[i]) for(int j=0;j<=d-a;j++) p[i+j]=(p[i+j]+g[i]*h[j])%q;
        irr[d][encode(p,d)]=0; } } } }
int main(int ac,char**av){ q=atoi(av[1]); n=atoi(av[2]); int H=atoi(av[3]); int k=ac-4; int P[64]; for(int i=0;i<k;i++)P[i]=atoi(av[4+i]); P[k]=1;
  for(int d=1;d<=n;d++) sieve(d);
  long N=ipow(q,n), NI=ipow(q,n-H), NR=ipow(q,k);
  /* classe de chaque f : reste modulo P, codé en base q */
  double *cnt=calloc(NI*NR,sizeof(double)); long tot=0;
  int c[64];
  for(long idx=0;idx<N;idx++){ if(!irr[n][idx]) continue; decode(idx,n,c);
    for(int i=n;i>=k;i--){ int t=c[i]; if(!t)continue; for(int j=0;j<=k;j++) c[i-k+j]=((c[i-k+j]-t*P[j])%q+q)%q; }
    long r=encode(c,k); cnt[(idx/ipow(q,H))*NR+r]+=1; tot++; }
  double *mu=calloc(NR,sizeof(double)); for(long I=0;I<NI;I++) for(long r=0;r<NR;r++) mu[r]+=cnt[I*NR+r]; for(long r=0;r<NR;r++) mu[r]/=NI;
  printf("q=%d n=%d h=%d k=%d : %ld irréductibles, %ld intervalles, moyenne par classe %.3f\n",q,n,H,k,tot,NI,mu[1]);
  /* troisièmes moments centrés pour tous les triplets de classes non nulles distinctes */
  for(long a=1;a<NR;a++) for(long b=a+1;b<NR;b++) for(long e=b+1;e<NR;e++){ double s=0;
      for(long I=0;I<NI;I++) s+=(cnt[I*NR+a]-mu[a])*(cnt[I*NR+b]-mu[b])*(cnt[I*NR+e]-mu[e]);
      printf("T %ld %ld %ld %.6f\n",a,b,e,s/NI/mu[a]); }
  return 0; }

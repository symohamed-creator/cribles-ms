/* kw.c — ce qu'une roue sait lire (Kronecker–Weber), encart IX.
   Pour chaque premier p < N, nombre de racines modulo p de quatre polynômes :
     f1 = x^2 + 1, f2 = x^2 + x + 41 (par le critère d'Euler sur le discriminant),
     f3 = x^3 - 2, f4 = x^3 - x - 1 (par pgcd(x^p - x, f) dans F_p[x]).
   Puis, pour chaque largeur m <= M, on teste si nu(p) ne dépend que de la colonne p mod m
   (premiers p ne divisant ni m ni le discriminant).  Usage : ./kw N M  */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
static u64 pw(u64 a, u64 e, u64 p){ u64 r=1; a%=p; while(e){ if(e&1) r=r*a%p; a=a*a%p; e>>=1;} return r; }
/* polynômes de degré < 3 modulo f = x^3 + c2 x^2 + c1 x + c0, coefficients dans F_p */
static void mulmod(const u64*a,const u64*b,u64*r,const u64*c,u64 p){
  u64 t[5]={0,0,0,0,0};
  for(int i=0;i<3;i++) for(int j=0;j<3;j++) t[i+j]=(t[i+j]+a[i]*b[j])%p;
  for(int k=4;k>=3;k--){ u64 h=t[k]; if(!h) continue; t[k]=0;
    /* x^k = x^(k-3) * x^3 = x^(k-3) * (-c2 x^2 - c1 x - c0) */
    t[k-1]=(t[k-1]+(p-c[2])%p*h)%p; t[k-2]=(t[k-2]+(p-c[1])%p*h)%p; t[k-3]=(t[k-3]+(p-c[0])%p*h)%p; }
  r[0]=t[0]; r[1]=t[1]; r[2]=t[2];
}
static int deg(const u64*a,int n){ for(int i=n-1;i>=0;i--) if(a[i]) return i; return -1; }
/* pgcd de deux polynômes (degré <= 3) dans F_p[x] ; renvoie le degré du pgcd */
static int gcddeg(u64*a,int na,u64*b,int nb,u64 p){
  u64 A[4]={0},B[4]={0}; memcpy(A,a,na*8); memcpy(B,b,nb*8);
  int da=deg(A,4), db=deg(B,4);
  while(db>=0){
    while(da>=db && da>=0){
      u64 inv=pw(B[db],p-2,p), q=A[da]*inv%p; int s=da-db;
      for(int i=0;i<=db;i++) A[i+s]=(A[i+s]+p-q*B[i]%p)%p;
      da=deg(A,4);
    }
    u64 T[4]; memcpy(T,A,32); memcpy(A,B,32); memcpy(B,T,32); int t=da; da=db; db=t;
  }
  return da;
}
static int nu_cubic(const u64*c,u64 p){ /* nombre de racines de x^3+c2x^2+c1x+c0 mod p (p ne divise pas disc) */
  u64 r[3]={1,0,0}, b[3]={0,1,0};
  u64 e=p; while(e){ if(e&1) mulmod(r,b,r,c,p); mulmod(b,b,b,c,p); e>>=1; }
  r[1]=(r[1]+p-1)%p;                       /* x^p - x */
  u64 f[4]={c[0]%p,c[1]%p,c[2]%p,1};
  if(deg(r,3)<0) return 3;                 /* x^p = x modulo f : toutes les racines */
  return gcddeg(f,4,r,3,p);
}
int main(int argc,char**argv){
  long N = argc>1? atol(argv[1]) : 10000000L; int M = argc>2? atoi(argv[2]) : 1000;
  char *comp = calloc(N+1,1);
  for(long i=2;i*i<=N;i++) if(!comp[i]) for(long j=i*i;j<=N;j+=i) comp[j]=1;
  long np=0; for(long i=2;i<=N;i++) if(!comp[i]) np++;
  u64 *P = malloc(np*8); signed char (*NU)[4] = malloc(np*4); long k=0;
  for(long i=2;i<=N;i++) if(!comp[i]) P[k++]=i;
  long D[4]={-4,-163,-108,-23};
  u64 c3[3]={0,0,0}, c4[3]={0,0,0};
  long freq[4][4]; memset(freq,0,sizeof freq); long nfreq[4]={0,0,0,0}; double sum[4]={0,0,0,0};
  for(long i=0;i<np;i++){
    u64 p=P[i];
    for(int f=0;f<4;f++){
      if(p<5 || (-D[f])%p==0){ NU[i][f]=-1; continue; }
      int v;
      if(f<2){ u64 d=(u64)((D[f]%(long)p+(long)p)%(long)p); u64 l=pw(d,(p-1)/2,p); v = (l==1)?2:0; }
      else if(f==2){ c3[0]=p-2; c3[1]=0; c3[2]=0; v=nu_cubic(c3,p); }
      else { c4[0]=p-1; c4[1]=p-1; c4[2]=0; v=nu_cubic(c4,p); }
      NU[i][f]=v; freq[f][v]++; nfreq[f]++; sum[f]+=v;
    }
  }
  const char *nom[4]={"x^2+1","x^2+x+41","x^3-2","x^3-x-1"};
  printf("N %ld M %d premiers %ld\n",N,M,np);
  for(int f=0;f<4;f++)
    printf("FREQ %s n %ld nu0 %ld nu1 %ld nu2 %ld nu3 %ld moyenne %.6f\n",nom[f],nfreq[f],freq[f][0],freq[f][1],freq[f][2],freq[f][3],sum[f]/nfreq[f]);
  /* test des roues */
  signed char *seen = malloc((size_t)M*(M+1));
  for(int f=0;f<4;f++){
    int nok=0, first=0; long okm[64]; 
    for(int m=1;m<=M;m++){
      memset(seen,-1,m);
      int conflit=0;
      for(long i=0;i<np && !conflit;i++){
        int v=NU[i][f]; if(v<0) continue; u64 p=P[i]; if(m%p==0) continue;
        int a=p%m;
        if(seen[a]<0) seen[a]=v; else if(seen[a]!=v) conflit=1;
      }
      if(!conflit){ if(!first) first=m; if(nok<64) okm[nok]=m; nok++; }
    }
    printf("ROUE %s plus_petite %d nombre_ok %d :",nom[f],first,nok);
    for(int j=0;j<nok && j<12;j++) printf(" %ld",okm[j]); printf("\n");
  }
  /* rayon + : premiers p = 1 mod 6 < 400 et nu(x^3 - 2) */
  printf("RAYON+");
  for(long i=0;i<np && P[i]<700;i++) if(P[i]%6==1) printf(" %llu:%d",(unsigned long long)P[i],NU[i][2]);
  printf("\n");
  return 0;
}

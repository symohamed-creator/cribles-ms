#include <omp.h>
// Loi de Legendre dans F_3[T] : K(u,v;h) = somme des S0(0,h1,h2) sur h_i = G k_i, deg h_i < h,
// h_i mod P dans les classes (u,v), P = T^2+1, gardiens G = T^3 - T (les irreductibles de norme 3) et P.
// usage: ./shell h  -> imprime K(u,v) pour u,v dans F_9 (codes a+3b, residus a+bT)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int D; static int NP;           // D = h-3 : deg k < D
static int *dg;                         // degre
static int pw3[40];
// polynomes codes en base 3, coefficient i = chiffre i
static int padd(int a,int b){int r=0;for(int i=0;i<D+3;i++){int x=(a/pw3[i]%3+b/pw3[i]%3)%3;r+=x*pw3[i];}return r;}
static int psub(int a,int b){int r=0;for(int i=0;i<D+3;i++){int x=(a/pw3[i]%3-b/pw3[i]%3+3)%3;r+=x*pw3[i];}return r;}
static int deg(int a){int d=-1;for(int i=0;a;i++){if(a%3)d=i;a/=3;}return d;}
// multiplication tronquee (on n'en a besoin que pour residus et diviseurs de petits degres)
static void tocoef(int a,int*c,int n){for(int i=0;i<n;i++){c[i]=a%3;a/=3;}}
// reste de a modulo m (coefficients)
static int pmod(int a,int m){int ca[64]={0},cm[64]={0};int da=deg(a),dm=deg(m);if(da<0)return 0;tocoef(a,ca,da+1);tocoef(m,cm,dm+1);
  int inv=cm[dm]; // 1 ou 2, inverse = lui-meme
  for(int i=da;i>=dm;i--){int c=ca[i];if(!c)continue;int f=(c*inv)%3;for(int j=0;j<=dm;j++)ca[i-dm+j]=((ca[i-dm+j]-f*cm[j])%3+3)%3;}
  int r=0;for(int i=dm-1;i>=0;i--)r=r*3+ca[i];return r;}
int main(int ac,char**av){int h=atoi(av[1]);D=h-3;pw3[0]=1;for(int i=1;i<40;i++)pw3[i]=pw3[i-1]*3;
  int M=pw3[D]; // k de degre < D
  // facteurs premiers non gardiens de chaque k (codes de polynomes unitaires irreductibles de degre >=2, P exclu)
  // on enumere les unitaires irreductibles de degre 2..D-1 par crible sur les unitaires
  int Pc=1+0*3+1*9; // T^2+1 : coefficients (1,0,1)
  int *isirr=calloc(pw3[D+1],sizeof(int));
  // liste des unitaires de degre d : code = c + 3^d avec c < 3^d
  int nirr=0; static int irr[200000],irrd[200000];
  for(int d=1;d<D;d++)for(int c=0;c<pw3[d];c++){int f=c+pw3[d];int ok=1;
     for(int t=0;t<nirr&&ok;t++){if(2*irrd[t]>d)break; if(pmod(f,irr[t])==0)ok=0;}
     if(ok){irr[nirr]=f;irrd[nirr]=d;nirr++;}}
  // trier irr par degre : deja par degre croissant
  double *L=malloc(M*sizeof(double)); int (*fl)[8]=malloc(M*sizeof(*fl)); int *nf=calloc(M,sizeof(int));
  for(int k=1;k<M;k++){L[k]=1;int dk=deg(k);
    for(int t=0;t<nirr&&irrd[t]<=dk;t++){ if(pmod(k,irr[t])==0){ if(irrd[t]==1) continue; if(irr[t]==Pc) continue;
        double n=pw3[irrd[t]]; L[k]*=(n-2)/(n-3); fl[k][nf[k]++]=t; }}}
  // constantes C3, C2 sur les irreductibles de degre >=2, P exclu
  double lC3=0,lC2=0; for(int d=2;d<60;d++){double I=0; // nb unitaires irreductibles de degre d
     for(int e=1;e<=d;e++) if(d%e==0){int m=d/e,mu=1,x=e;for(int p=2;p<=x;p++)if(x%p==0){x/=p;if(x%p==0){mu=0;break;}mu=-mu;} I+=mu*pow(3,m);} I/=d; if(d==2)I-=1;
     double n=pow(3,d); lC3+=I*(log1p(-3/n)-3*log1p(-1/n)); lC2+=I*(log1p(-2/n)-2*log1p(-1/n)); }
  double C3=exp(lC3),C2=exp(lC2);
  double *S2=malloc(M*sizeof(double)); for(int k=1;k<M;k++){double s=C2;for(int i=0;i<nf[k];i++){double n=pw3[irrd[fl[k][i]]];s*=(n-1)/(n-2);}S2[k]=s;}
  // residus mod P de h = G k : G = T^3 - T = (0,2,0,1) ; G mod P : T^3 = -T  => G = -T - T = -2T = T  (mod 3)
  int Gc=0*1+2*3+0*9+1*27; int *res=malloc(M*sizeof(int));
  // produit G*k mod P : calculer k mod P puis multiplier par G mod P dans F9
  int Gm=pmod(Gc,Pc); // a+3b
  for(int k=0;k<M;k++){int r=pmod(k,Pc); int a=r%3,b=r/3, c=Gm%3,dd=Gm/3; // (a+bT)(c+dT) = ac - bd + (ad+bc)T
     int x=((a*c-b*dd)%3+3)%3, y=(a*dd+b*c)%3; res[k]=x+3*y;}
  static double K[9][9];
  static double KT[2][9][9];
  #pragma omp parallel for schedule(dynamic,16)
  for(int k1=1;k1<M;k1++){ int tid=omp_get_thread_num(); for(int k2=k1+1;k2<M;k2++){ int dd=psub(k2,k1);
      double s3=C3*L[k1]*L[k2]*L[dd];
      for(int i=0;i<nf[k1];i++)for(int j=0;j<nf[k2];j++) if(fl[k1][i]==fl[k2][j]){double n=pw3[irrd[fl[k1][i]]]; double r2=(n-2)/(n-3); s3*= ((n-1)/(n-3))/(r2*r2*r2);}
      double s0=s3-S2[k1]-S2[k2]-S2[dd]+2; KT[tid][res[k1]][res[k2]]+=s0; KT[tid][res[k2]][res[k1]]+=s0; }}
  for(int t=0;t<2;t++)for(int u=0;u<9;u++)for(int v=0;v<9;v++)K[u][v]+=KT[t][u][v];
  printf("h %d C3 %.10f C2 %.10f nirr %d\n",h,C3,C2,nirr);
  for(int u=0;u<9;u++){for(int v=0;v<9;v++)printf("%.8e ",K[u][v]);printf("\n");}
}

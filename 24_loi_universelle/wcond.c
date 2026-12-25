// Loi H/cond avec poids : sharp, triangle, cos^2 ; N = 30 ; blocs H = 9720 et 3240
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  u64 X0=strtoull(argv[1],0,10), X1=strtoull(argv[2],0,10);
  int Hs[2]={9720,3240}; int NW=3;
  u64 lim=(u64)sqrt((double)X1)+2; char*sp=calloc(lim+1,1); int*pr=malloc(sizeof(int)*lim); int np=0;
  for(u64 i=2;i<=lim;i++) if(!sp[i]){pr[np++]=i; for(u64 j=i*i;j<=lim;j+=i) sp[j]=1;}
  int cls[8]={1,7,11,13,17,19,23,29}; int idx[30]; for(int i=0;i<30;i++)idx[i]=-1; for(int i=0;i<8;i++)idx[cls[i]]=i;
  double complex chi[8][8]; int cond[8]; int dl5[5]={-1,0,1,3,2};
  for(int e3=0;e3<2;e3++)for(int e5=0;e5<4;e5++){int k=e3*4+e5; cond[k]=(e3?3:1)*(e5?5:1);
    for(int i=0;i<8;i++){int a=cls[i]; double ph=(e3?((a%3==2)?0.5:0):0)+ e5*dl5[a%5]/4.0; chi[k][i]=cexp(2*I*M_PI*ph);} }
  // poids
  double *W[2][3]; double S1w[2][3], S2w[2][3];
  for(int h=0;h<2;h++){int H=Hs[h]; for(int w=0;w<NW;w++){ W[h][w]=malloc(sizeof(double)*H); S1w[h][w]=0;S2w[h][w]=0;
    for(int t=0;t<H;t++){ double u=(t+0.5)/H, v;
      if(w==0) v=1; else if(w==1) v=1-fabs(2*u-1); else v=sin(M_PI*u)*sin(M_PI*u);
      W[h][w][t]=v; S1w[h][w]+=v; S2w[h][w]+=v*v; } } }
  double V[2][3][8]; double M[2][3]; memset(V,0,sizeof V); memset(M,0,sizeof M);
  u64 SEG=9720ULL*1000; char*s=malloc(SEG);
  for(u64 L=X0; L<X1; L+=SEG){
    u64 R=L+SEG; if(R>X1)R=X1; memset(s,1,R-L);
    for(int i=0;i<np;i++){u64 p=pr[i]; if(p*p>=R)break; u64 st=((L+p-1)/p)*p; if(st<p*p)st=p*p; for(u64 j=st;j<R;j+=p) s[j-L]=0;}
    for(int h=0;h<2;h++){ int H=Hs[h];
      for(u64 b=L;b+H<=R;b+=H){ double lx=log((double)b+H/2);
        for(int w=0;w<NW;w++){ double complex Sx[8]={0}; double *ww=W[h][w];
          for(u64 n=b;n<b+H;n++) if(s[n-L]){int r=idx[n%30]; if(r>=0){ for(int k=0;k<8;k++) Sx[k]+=ww[n-b]*chi[k][r]; }}
          double mu=S1w[h][w]/lx; Sx[0]-=mu;
          for(int k=0;k<8;k++) V[h][w][k]+=creal(Sx[k]*conj(Sx[k]));
          M[h][w]+=S2w[h][w]/lx; } } }
  }
  const char*wn[3]={"net","triangle","cos2"};
  for(int h=0;h<2;h++) for(int w=0;w<NW;w++){ printf("%d %s",Hs[h],wn[w]); for(int k=0;k<8;k++) printf(" %d:%.4f",cond[k],V[h][w][k]/M[h][w]); printf("\n"); }
}

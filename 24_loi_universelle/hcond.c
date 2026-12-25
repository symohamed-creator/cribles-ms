// Loi H/cond : variance des sommes tordues S_chi par blocs de longueur H, N = 30
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  u64 X0=strtoull(argv[1],0,10), X1=strtoull(argv[2],0,10);
  int NH=4; int Hs[4]={9720,3240,1944,648};
  // petits premiers
  u64 lim=(u64)sqrt((double)X1)+2; char*sp=calloc(lim+1,1); int*pr=malloc(sizeof(int)*lim); int np=0;
  for(u64 i=2;i<=lim;i++) if(!sp[i]){pr[np++]=i; for(u64 j=i*i;j<=lim;j+=i) sp[j]=1;}
  // caractères mod 30 : mod 3 (e3 in 0,1) x mod 5 (e5 in 0..3), gen 2 mod 5
  int cls[8]={1,7,11,13,17,19,23,29}; int idx[30]; for(int i=0;i<30;i++)idx[i]=-1; for(int i=0;i<8;i++)idx[cls[i]]=i;
  double complex chi[8][8]; int cond[8];
  int dl5[5]={-1,0,1,3,2}; // 2^0=1,2^1=2,2^2=4,2^3=3
  for(int e3=0;e3<2;e3++)for(int e5=0;e5<4;e5++){int k=e3*4+e5; cond[k]=(e3?3:1)*(e5?5:1);
    for(int i=0;i<8;i++){int a=cls[i]; double ph=(e3?((a%3==2)?0.5:0):0)+ e5*dl5[a%5]/4.0; chi[k][i]=cexp(2*I*M_PI*ph);} }
  double V[4][8]; double M[4]; long nb[4]; memset(V,0,sizeof V); memset(M,0,sizeof M); memset(nb,0,sizeof nb);
  u64 SEG=9720ULL*1000; char*s=malloc(SEG);
  // comptes par blocs de 648 (plus petit H) puis agrégation
  int base=648; int mult[4]={15,5,3,1};
  int cnt[15][8]; int sub=0;
  for(u64 L=X0; L<X1; L+=SEG){
    u64 R=L+SEG; if(R>X1)R=X1; memset(s,1,R-L);
    for(int i=0;i<np;i++){u64 p=pr[i]; if(p*p>=R)break; u64 st=((L+p-1)/p)*p; if(st<p*p)st=p*p; for(u64 j=st;j<R;j+=p) s[j-L]=0;}
    for(u64 b=L;b+base<=R;b+=base){
      int c8[8]={0}; for(u64 n=b;n<b+base;n++) if(s[n-L]){int r=idx[n%30]; if(r>=0)c8[r]++;}
      memcpy(cnt[sub],c8,sizeof c8); sub++;
      if(sub==15){ // bloc de 9720 complet : 15 sous-blocs
        double lx=log((double)b);
        for(int h=0;h<NH;h++){ int m=mult[h];
          for(int g=0;g<15/m;g++){ double complex S[8]={0}; int tot=0; int c[8]={0};
            for(int u=g*m;u<(g+1)*m;u++) for(int r=0;r<8;r++) c[r]+=cnt[u][r];
            double mu=(double)Hs[h]/lx; // attendu total (premiers > 5)
            for(int k=0;k<8;k++){ double complex z=0; for(int r=0;r<8;r++) z+=chi[k][r]*c[r]; if(k==0) z-=mu; V[h][k]+=creal(z*conj(z)); }
            M[h]+=mu; nb[h]++; } }
        sub=0; }
    }
  }
  printf("H");
  for(int k=0;k<8;k++) printf("  c%d",cond[k]); printf("\n");
  for(int h=0;h<NH;h++){ printf("%d",Hs[h]); for(int k=0;k<8;k++) printf(" %.4f",V[h][k]/M[h]); printf("   nb=%ld\n",nb[h]); }
}

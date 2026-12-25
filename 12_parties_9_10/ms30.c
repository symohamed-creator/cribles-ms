// MS-30 jusqu'à X : (1) avances entre colonnes, échantillonnées en échelle log ; (2) transitions entre colonnes de premiers consécutifs ;
// (3) blocs de 9 720 sur [B0, X] : comptes par colonne, pour la matrice de covariance.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64;
int col[30]; int C[8]={1,7,11,13,17,19,23,29};
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10), B0=strtoull(argv[2],0,10); u64 H=9720;
  for(int i=0;i<30;i++)col[i]=-1; for(int k=0;k<8;k++)col[C[k]]=k;
  u64 r=(u64)sqrt((double)X)+2; char*c=calloc(r+1,1); u64*pr=malloc(8*r); long np=0;
  for(u64 i=2;i<=r;i++){ if(c[i])continue; pr[np++]=i; for(u64 j=i*i;j<=r;j+=i)c[j]=1; }
  long long cnt[8]={0}; double lead[8][8]={{0}}; double wtot=0; long long tr[8][8]={{0}}; int last=-1;
  double nextS=1e4, fac=pow(10,1.0/2000);
  FILE*fb=fopen("blocs.bin","wb"); int bc[8]={0}; u64 bstart=B0;
  u64 S=1<<22; unsigned char*seg=malloc(S);
  for(u64 lo=0; lo<X; lo+=S){ u64 hi=lo+S; if(hi>X)hi=X; memset(seg,1,hi-lo);
    for(long i=0;i<np;i++){ u64 p=pr[i]; if(p*p>=hi)break; u64 st=(lo+p-1)/p*p; if(st<p*p)st=p*p; for(u64 j=st;j<hi;j+=p) seg[j-lo]=0; }
    for(u64 n=(lo<7?7:lo); n<hi; n++){
      if(n>=bstart+H && n>=B0){ fwrite(bc,sizeof(int),8,fb); memset(bc,0,sizeof bc); bstart+=H; }
      if(!seg[n-lo]) continue; int k=col[n%30]; if(k<0) continue;
      cnt[k]++; if(last>=0) tr[last][k]++; last=k;
      if(n>=B0 && n<bstart+H) bc[k]++;
      if((double)n>=nextS){ double w=1; for(int a=0;a<8;a++)for(int b=0;b<8;b++) if(cnt[a]>cnt[b]) lead[a][b]+=w; wtot+=w; nextS*=fac; }
    }
  }
  fclose(fb);
  FILE*f=fopen("lead.txt","w"); for(int a=0;a<8;a++){for(int b=0;b<8;b++)fprintf(f,"%.5f ",lead[a][b]/wtot);fprintf(f,"\n");} fclose(f);
  f=fopen("trans.txt","w"); for(int a=0;a<8;a++){for(int b=0;b<8;b++)fprintf(f,"%lld ",tr[a][b]);fprintf(f,"\n");} fclose(f);
  printf("comptes :"); for(int k=0;k<8;k++)printf(" %lld",cnt[k]); printf("\n");
}

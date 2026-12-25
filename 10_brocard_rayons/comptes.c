// Comptes par rayon dans chaque marche ]p², q²[ jusqu'à X, et écarts maximaux sur chaque rayon.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
int main(int argc,char**argv){
  u64 X=argc>1?strtoull(argv[1],0,10):10000000000ULL;
  u64 R=(u64)sqrt((double)X)+2;
  uint8_t *c=calloc(R+1,1); u64 *pr=malloc(sizeof(u64)*R); long np=0;
  for(u64 i=2;i<=R;i++){ if(!c[i]){pr[np++]=i; for(u64 j=i*i;j<=R;j+=i)c[j]=1;} }
  // marches : indices des premiers p>=5 avec q^2 <= X
  long mk=2; // pr[2]=5
  u64 lo=pr[mk]*pr[mk], hi=pr[mk+1]*pr[mk+1];
  long cp=0,cm=0; // comptes de la marche courante
  double minr=1e9; u64 minp=0; long minc=1e9; u64 mincp=0; long minabs=1e9;
  long nmar=0;
  u64 lastp[2]={0,0}; u64 G[2]={0,0}; double gmaxl2[2]={0,0}, gmaxs[2]={0,0}; u64 gl2p[2]={0,0}, gsp[2]={0,0};
  const u64 S=1<<24; uint8_t *seg=malloc(S);
  FILE *fo=fopen("marches.txt","w");
  for(u64 a=0;a<X;a+=S){
    u64 b=a+S; if(b>X)b=X; memset(seg,0,b-a);
    for(long i=0;i<np && pr[i]*pr[i]<b;i++){ u64 p=pr[i]; u64 st=(a+p-1)/p*p; if(st<p*p)st=p*p; for(u64 j=st;j<b;j+=p) seg[j-a]=1; }
    for(u64 n=(a<5?5:a);n<b;n++){ if(seg[n-a]) continue; int r=n%6; if(r!=1&&r!=5) continue;
      int k=(r==1)?0:1;
      if(lastp[k]){ u64 g=n-lastp[k]; if(g>G[k]){G[k]=g; double l=log((double)n); double rl=g/(l*l), rs=g/sqrt((double)n);
          if(n>1000){ if(rl>gmaxl2[k]){gmaxl2[k]=rl;gl2p[k]=n;} if(rs>gmaxs[k]){gmaxs[k]=rs;gsp[k]=n;} } } }
      lastp[k]=n;
      while(n>=hi && mk+1<np){ // ferme la marche
         if(hi<=X){ nmar++; double L=(double)(hi-lo); double e=(L/2)/log((double)lo); // attendu par rayon ~ L/(2 ln)
            long m=cp<cm?cp:cm; double rr=m/e; if(rr<minr && pr[mk]>=11){minr=rr;minp=pr[mk];}
            if(m<minabs){minabs=m;mincp=pr[mk];}
            fprintf(fo,"%llu %llu %ld %ld %.2f\n",(unsigned long long)pr[mk],(unsigned long long)pr[mk+1],cp,cm,e);
         }
         mk++; lo=pr[mk]*pr[mk]; hi=pr[mk+1]*pr[mk+1]; cp=cm=0; }
      if(n>lo && n<hi){ if(k==0)cp++; else cm++; }
    }
  }
  fclose(fo);
  printf("marches completes %ld ; min absolu par rayon %ld (p=%llu) ; min ratio/attendu %.3f (p=%llu)\n",nmar,minabs,(unsigned long long)mincp,minr,(unsigned long long)minp);
  for(int k=0;k<2;k++) printf("rayon %s : ecart max %llu ; max G/ln^2 %.3f (fin %llu) ; max G/sqrt %.3f (fin %llu)\n",k?"6k-1":"6k+1",(unsigned long long)G[k],gmaxl2[k],(unsigned long long)gl2p[k],gmaxs[k],(unsigned long long)gsp[k]);
}

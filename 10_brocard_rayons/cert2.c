// Certificat ancré au carré, pour chaque rayon séparément, par séparation et évaluation.
// Question : existe-t-il des restes quadratiques s_r (r gardien < p) qui laissent au plus T cases vivantes
// sur le rayon dans la marche de jumeaux p² -> (p+2)² ? Le minimum garanti est le plus petit T faisable.
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define W 4
typedef struct { uint64_t w[W]; } bs;
static int pc(const bs*a){int c=0;for(int i=0;i<W;i++)c+=__builtin_popcountll(a->w[i]);return c;}
static int pcand(const bs*a,const bs*b){int c=0;for(int i=0;i<W;i++)c+=__builtin_popcountll(a->w[i]&b->w[i]);return c;}
int ng,G[100],nqr[100],qr[100][200]; bs K[100][400]; int T; long long nodes;
int dfs(int d, bs m){
  nodes++;
  int u=pc(&m); if(u<=T) return 1; if(d==ng) return 0;
  // borne : chaque gardien restant couvre au plus son meilleur recouvrement sur m
  int cov=0; for(int e=d;e<ng;e++){ int b=0; for(int i=0;i<nqr[e];i++){int c=pcand(&m,&K[e][qr[e][i]]); if(c>b)b=c;} cov+=b; if(u-cov<=T)break; }
  if(u-cov>T) return 0;
  // essayer d'abord les restes qui couvrent le plus
  int ord[200],sc[200],n=nqr[d];
  for(int i=0;i<n;i++){ord[i]=qr[d][i]; sc[i]=pcand(&m,&K[d][ord[i]]);}
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(sc[j]>sc[i]){int t=sc[i];sc[i]=sc[j];sc[j]=t;t=ord[i];ord[i]=ord[j];ord[j]=t;}
  for(int i=0;i<n;i++){ bs x=m; for(int k=0;k<W;k++) x.w[k]&=~K[d][ord[i]].w[k]; if(dfs(d+1,x)) return 1; }
  return 0;
}
int isp(int n){if(n<2)return 0;for(int d=2;d*d<=n;d++)if(n%d==0)return 0;return 1;}
int main(int argc,char**argv){
  int pmax=argc>1?atoi(argv[1]):200;
  for(int p=5;p<=pmax;p++){ if(!isp(p)||!isp(p+2))continue;
    int L=4*p+4; clock_t t0=clock();
    int res[2];
    for(int ry=0;ry<2;ry++){ int want=(ry==0)?0:4; int idx[2000],nc=0;
      for(int m=1;m<L;m++) idx[m]=(m%6==want)?nc++:-1;
      bs base; memset(&base,0,sizeof base); for(int i=0;i<nc;i++) base.w[i/64]|=1ULL<<(i%64);
      for(int m=1;m<L;m++) if(idx[m]>=0 && m%p==0) base.w[idx[m]/64]&=~(1ULL<<(idx[m]%64));
      ng=0; for(int r=5;r<p;r++){ if(!isp(r))continue; G[ng]=r; nqr[ng]=0; int seen[400]={0};
        for(int x=1;x<r;x++){int s=x*x%r; if(!seen[s]){seen[s]=1; qr[ng][nqr[ng]++]=s;}}
        for(int s=0;s<r;s++){ memset(&K[ng][s],0,sizeof(bs)); for(int m=1;m<L;m++) if(idx[m]>=0 && (s+m)%r==0) K[ng][s].w[idx[m]/64]|=1ULL<<(idx[m]%64); }
        ng++; }
      for(T=0;;T++){ nodes=0; if(dfs(0,base)) break; }
      res[ry]=T; }
    printf("p=%3d cases/rayon %3d | garantis : rayon + %d, rayon - %d | %.1fs\n",p,(L-1)/6+0,res[0],res[1],(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);
  }
}

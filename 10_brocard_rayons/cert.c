// Certificat « ancré au carré » : la marche de jumeaux p² -> (p+2)² commence sur un carré.
// Modulo chaque gardien r < p, p² est un reste quadratique non nul. On prend le pire cas
// sur toutes les combinaisons de restes quadratiques, et on compte les cases survivantes par rayon.
#include <stdio.h>
#include <stdint.h>
int p, G[20], ng, ncell[2]; uint64_t KILL[20][64][2]; int qr[20][64], nqr[20];
int best; long long leaves; long long hist[64];
static int pc(uint64_t x){return __builtin_popcountll(x);}
void dfs(int d, uint64_t a, uint64_t b){
  if(d==ng){ int m=pc(a)<pc(b)?pc(a):pc(b); if(m<best)best=m; hist[m]++; leaves++; return; }
  for(int i=0;i<nqr[d];i++){ int s=qr[d][i]; dfs(d+1, a&~KILL[d][s][0], b&~KILL[d][s][1]); }
}
int isp(int n){if(n<2)return 0;for(int d=2;d*d<=n;d++)if(n%d==0)return 0;return 1;}
int main(int argc,char**argv){
  for(p=5;p<=43;p++){ if(!isp(p)||!isp(p+2))continue;
    int L=4*p+4; // m de 1 à L-1
    // cases : rayon + : m ≡ 0 mod 6 ; rayon − : m ≡ 4 mod 6
    int idx[400]; int ray[400]; ncell[0]=ncell[1]=0;
    for(int m=1;m<L;m++){ if(m%6==0){ray[m]=0;idx[m]=ncell[0]++;} else if(m%6==4){ray[m]=1;idx[m]=ncell[1]++;} else ray[m]=-1; }
    uint64_t A=(ncell[0]==64)?~0ULL:((1ULL<<ncell[0])-1), B=((1ULL<<ncell[1])-1);
    // gardien p : tue m ≡ 0 mod p (fixe)
    for(int m=1;m<L;m++) if(ray[m]>=0 && m%p==0){ if(ray[m]==0)A&=~(1ULL<<idx[m]); else B&=~(1ULL<<idx[m]); }
    ng=0; for(int r=5;r<p;r++){ if(!isp(r))continue; G[ng]=r; nqr[ng]=0;
      int seen[64]={0}; for(int x=1;x<r;x++){int s=x*x%r; if(!seen[s]){seen[s]=1; qr[ng][nqr[ng]++]=s;}}
      for(int s=0;s<r;s++){ KILL[ng][s][0]=KILL[ng][s][1]=0;
        for(int m=1;m<L;m++) if(ray[m]>=0 && (s+m)%r==0) KILL[ng][s][ray[m]]|=1ULL<<idx[m]; }
      ng++; }
    best=99; leaves=0; for(int i=0;i<64;i++)hist[i]=0;
    dfs(0,A,B);
    long long under2=hist[0]+hist[1];
    printf("p=%2d cases/rayon %2d | pire cas ancre au carre : %d premier(s) | combinaisons %lld, dont <2 : %lld (%.4f%%)\n",
      p,ncell[0],best,leaves,under2,100.0*under2/leaves);
    fflush(stdout);
  }
}

// Covariances des comptes des 8 colonnes du MS-30 pour les entiers z-rugueux de ]X0, X1],
// pour plusieurs niveaux z et longueurs de bloc H (H <= z). Centrage local (fenetre glissante).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef long long ll;
int main(int argc,char**argv){
  ll X0=atoll(argv[1]), X1=atoll(argv[2]); int H=atoi(argv[3]); int nz=argc-4; double Z[16]; for(int i=0;i<nz;i++) Z[i]=atof(argv[4+i]);
  ll zmax=0; for(int i=0;i<nz;i++) if(Z[i]>zmax) zmax=(ll)Z[i];
  // petits premiers
  char*s=calloc(zmax+1,1); int*P=malloc(sizeof(int)*(zmax/2+10)); int np=0;
  for(ll i=2;i<=zmax;i++){ if(!s[i]){P[np++]=i; for(ll j=i*i;j<=zmax;j+=i) s[j]=1;} }
  int col[30]; memset(col,-1,sizeof col); int cs[8]={1,7,11,13,17,19,23,29}; for(int i=0;i<8;i++) col[cs[i]]=i;
  ll nb=(X1-X0)/H; // blocs
  // comptes par bloc, par z, par colonne : uint16
  uint16_t *cnt=calloc((size_t)nb*nz*8,sizeof(uint16_t));
  ll SEG=1<<26; uint16_t*lp=malloc(sizeof(uint16_t)*SEG); // indice+1 du plus petit facteur premier (0 = aucun <= zmax)
  double tot[16]={0};
  for(ll a=X0; a<X0+nb*(ll)H; a+=SEG){ ll b=a+SEG; if(b>X0+nb*(ll)H) b=X0+nb*(ll)H; ll L=b-a; memset(lp,0,sizeof(uint16_t)*L);
    for(int i=0;i<np;i++){ ll p=P[i]; ll st=((a+p-1)/p)*p; for(ll m=st;m<b;m+=p) if(!lp[m-a]) lp[m-a]=i+1; }
    for(ll n=a;n<b;n++){ int c=col[n%30]; if(c<0) continue; int k=lp[n-a]; ll blk=(n-X0)/H;
      for(int j=0;j<nz;j++){ if(k==0 || P[k-1]>Z[j]){ cnt[(blk*nz+j)*8+c]++; tot[j]++; } } }
  }
  // centrage local : fenetre de W blocs
  int W=2000;
  for(int j=0;j<nz;j++){
    double C[8][8]; memset(C,0,sizeof C); double mean[8]={0};
    double *cum=calloc((nb+1)*8,sizeof(double));
    for(ll t=0;t<nb;t++) for(int c=0;c<8;c++) cum[(t+1)*8+c]=cum[t*8+c]+cnt[(t*nz+j)*8+c];
    ll used=0;
    for(ll t=W;t<nb-W;t++){ double d[8]; for(int c=0;c<8;c++){ double mu=(cum[(t+W+1)*8+c]-cum[(t-W)*8+c])/(2*W+1); d[c]=cnt[(t*nz+j)*8+c]-mu; mean[c]+=cnt[(t*nz+j)*8+c]; }
      for(int c=0;c<8;c++) for(int e=0;e<8;e++) C[c][e]+=d[c]*d[e]; used++; }
    double dens=tot[j]/(double)(nb*(ll)H); // densite parmi tous les entiers
    printf("z %.0f H %d blocs %lld densite %.6e\n",Z[j],H,used,dens);
    for(int c=0;c<8;c++){ for(int e=0;e<8;e++) printf(" %.6f",(C[c][e]/used)/(mean[c]/used)); printf("\n"); }
    free(cum);
  }
}

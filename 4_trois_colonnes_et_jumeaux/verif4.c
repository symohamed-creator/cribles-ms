/* Théorème 4, vérification exacte : survivants de z = 13 (période 30030), roue N = 30, H multiple de N.
   Covariance des comptes de jumeaux criblés entre deux colonnes, origine t parcourant toute la période,
   comparée à ρ₂ · G(H). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(){ int pr[]={2,3,5,7,11,13}; long Pz=30030,N=30; int H=600;
  char *s=malloc(Pz+H+10); for(long n=0;n<Pz+H+10;n++){ s[n]=1; for(int i=0;i<6;i++) if(n%pr[i]==0) s[n]=0; }
  int cols[]={11,17,29}; double rho2=(1-2./7)*(1-2./11)*(1-2./13);
  for(int x=0;x<3;x++) for(int y=x+1;y<3;y++){ int a=cols[x],b=cols[y]; double Sa=0,Sb=0,Sab=0;
    for(long t=0;t<Pz;t++){ long Ta=0,Tb=0; for(long n=t+1;n<=t+H;n++){ long m=n%Pz; int tw=s[m]&&s[(m+2)%Pz]; if(!tw) continue; if(n%N==a) Ta++; else if(n%N==b) Tb++; }
      Sa+=Ta; Sb+=Tb; Sab+=(double)Ta*Tb; }
    double Ea=Sa/Pz,Eb=Sb/Pz,cov=Sab/Pz-Ea*Eb;
    long c=b-a; double G=0; for(long h=-(H-1);h<=H-1;h++){ if(h==0||((h-c)%N+N)%N) continue; double R=1; int q[]={7,11,13};
      for(int i=0;i<3;i++){ int p=q[i]; long r=((h%p)+p)%p; int nu=4; if(r==0) nu=2; else if(r==2||r==p-2) nu=3; R*=(1.0-(double)nu/p)/((1-2.0/p)*(1-2.0/p)); }
      G+=(H-labs(h))*(R-1); } G/=H;
    printf("colonnes %d et %d : covariance/moyenne mesurée %.12f   ρ₂·G(H) %.12f   moyenne %.6f (prévue %.6f)\n",a,b,cov/Ea,rho2*G,Ea,H*rho2/N); }
  return 0; }

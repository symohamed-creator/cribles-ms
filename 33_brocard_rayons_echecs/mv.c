// Moyenne quadratique des écarts sur les deux rayons, fenêtres de longueur h = sqrt(X), x dans [X,3X]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  double Xd=atof(argv[1]); uint64_t X=(uint64_t)Xd, h=(uint64_t)floor(sqrt(Xd)), s=h/8; if(s<1)s=1; h=8*s;
  uint64_t lo=X, hi=3*X+h+1;
  uint64_t lim=(uint64_t)sqrt((double)hi)+2;
  char*sm=calloc(lim+1,1); uint32_t*pr=malloc(sizeof(uint32_t)*lim); int np=0;
  for(uint64_t i=2;i<=lim;i++) if(!sm[i]){pr[np++]=i; for(uint64_t j=i*i;j<=lim;j+=i) sm[j]=1;}
  uint64_t ng=(hi-lo)/s+1; double*G0=calloc(ng+1,sizeof(double)),*G1=calloc(ng+1,sizeof(double));
  const uint64_t SEG=1<<24; char*seg=malloc(SEG);
  double c0=0,c1=0; uint64_t nextg=lo; uint64_t gi=0;
  for(uint64_t a=lo;a<hi;a+=SEG){
    uint64_t b=a+SEG; if(b>hi)b=hi; memset(seg,0,b-a);
    for(int k=0;k<np;k++){uint64_t p=pr[k]; if(p*p>=b)break; uint64_t st=((a+p-1)/p)*p; if(st<p*p)st=p*p; for(uint64_t j=st;j<b;j+=p) seg[j-a]=1;}
    for(uint64_t n=a;n<b;n++){
      while(nextg<=n && gi<=ng){G0[gi]=c0;G1[gi]=c1;gi++;nextg+=s;}
      if(!seg[n-a] && n>3){ uint64_t m=n%6; if(m==1||m==5){double l=log((double)n); c0+=l; c1+= (m==1)?l:-l;} }
    }
  }
  while(gi<=ng){G0[gi]=c0;G1[gi]=c1;gi++;}
  // sum over grid x_j in [X,3X]
  uint64_t nj=(2*X)/s, w=h/s; double S0=0,S1=0,Sr1=0,Sr5=0; uint64_t e1=0,e5=0; double minr=1e9;
  for(uint64_t j=0;j<nj;j++){
    double d0=G0[j+w]-G0[j]-(double)h, d1=G1[j+w]-G1[j];
    S0+=d0*d0; S1+=d1*d1;
    double r1=(G0[j+w]-G0[j]+G1[j+w]-G1[j])/2, r5=(G0[j+w]-G0[j]-G1[j+w]+G1[j])/2;
    double q1=r1/(h/2.0), q5=r5/(h/2.0); if(q1<minr)minr=q1; if(q5<minr)minr=q5;
    Sr1+=(r1-h/2.0)*(r1-h/2.0); Sr5+=(r5-h/2.0)*(r5-h/2.0);
  }
  double I0=S0*s, I1=S1*s; double L=log(Xd);
  double Fb=2.0*pow(Xd,-1.5)*(I0+I1);
  printf("X=%.0e h=%llu  I0/(hX lnX)=%.4f I1/(hX lnX)=%.4f  borne F<=%.2f  lnX=%.1f  ln2X=%.0f  Fb/lnX=%.3f  plus pauvre fenetre/attendu=%.3f\n",
    Xd,(unsigned long long)h,I0/(h*Xd*L),I1/(h*Xd*L),Fb,L,L*L,Fb/L,minr);
  return 0;}

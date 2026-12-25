// LISEZMOI : test du lemme cible (composantes de dilatation de la somme des séries singulières connexes à trois termes, sur tous les écarts, facteur local en q retiré). Usage : ./tw H > KH.txt puis python3 proj.py.
// Somme tordue des séries singulières connexes à trois termes, sur tous les écarts.
// K[q][u][v] = sum_{h1,h2} (H - span)_+ * S0(0,h1,h2), u = h1 mod q, v = h2 mod q.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static const double C2=0.66016181584686957392781211, C3=2.8582485957192235/4.5;
int *spf; double *P2; // pair series 𝔖(h)
int main(int argc,char**argv){
  int H=atoi(argv[1]); int M=2*H+2;
  spf=calloc(M+1,sizeof(int));
  for(int i=2;i<=M;i++) if(!spf[i]) for(int j=i;j<=M;j+=i) if(!spf[j]) spf[j]=i;
  P2=calloc(M+1,sizeof(double));
  for(int h=1;h<=M;h++){ if(h&1){P2[h]=0;continue;} double s=2*C2; int n=h; while(n%2==0)n/=2;
    while(n>1){int p=spf[n]; while(n%p==0)n/=p; s*=(p-1.0)/(p-2.0);} P2[h]=s;}
  int Q[2]={13,17}; static double A3[2][17][17],A2[2][17][17],W[2][17][17];
  for(int h1=-H+1;h1<H;h1++){ if(h1==0)continue;
   for(int h2=-H+1;h2<H;h2++){ if(h2==0||h2==h1)continue;
    int mx=h1>h2?h1:h2; if(mx<0)mx=0; int mn=h1<h2?h1:h2; if(mn>0)mn=0; int w=H-(mx-mn); if(w<=0)continue;
    int d=h2-h1; int a=abs(h1),b=abs(h2),c=abs(d);
    // p=3
    int r1=((h1%3)+3)%3, r2=((h2%3)+3)%3; int nu=1+(r1!=0)+(r2!=0&&r2!=r1); if(r1!=0&&r2!=0&&r1==r2) nu=2;
    // recompute nu3 properly
    {int s[3]={0,r1,r2}; nu=1; if(s[1]!=s[0]) nu++; if(s[2]!=s[0]&&s[2]!=s[1]) nu++;}
    if(nu==3) { /* S3=0 */ }
    double S3=0;
    if(nu<3 && !(h1&1) && !(h2&1)){ S3=4.0*(nu==1?2.25:1.125)*C3;
      // primes >=5 dividing a,b,c
      int ps[64],np=0; int xs[3]={a,b,c};
      for(int k=0;k<3;k++){int n=xs[k]; while(n>1){int p=spf[n]; while(n%p==0)n/=p; if(p>=5){int f=0; for(int i=0;i<np;i++) if(ps[i]==p){f=1;break;} if(!f)ps[np++]=p;}}}
      for(int i=0;i<np;i++){int p=ps[i]; int nv; if(a%p==0&&b%p==0) nv=1; else nv=2; S3*=(p-(double)nv)/(p-3.0);}
    }
    double s2=P2[a]+P2[b]+P2[c];
    for(int k=0;k<2;k++){int q=Q[k]; int u=((h1%q)+q)%q, v=((h2%q)+q)%q; A3[k][u][v]+=w*S3; A2[k][u][v]+=w*s2; W[k][u][v]+=w;}
   }}
  for(int k=0;k<2;k++){int q=Q[k]; printf("Q %d %d\n",q,H); for(int u=0;u<q;u++){for(int v=0;v<q;v++){double q3=(q-3.0)*q*q/((q-1.0)*(q-1)*(q-1)), q2=(q-2.0)*q/((q-1.0)*(q-1)); printf("%.12e ",A3[k][u][v]/q3-A2[k][u][v]/q2+2*W[k][u][v]);} printf("\n");}}
}

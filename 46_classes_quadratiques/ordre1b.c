/* Premiers dans les classes quadratiques A_{b,r} = {n : floor(sqrt n) = b mod r}, n dans [X,2X].
   Pour chaque r : ecart relatif maximal a 1/r, et chi2/(r-1) (1 = hasard poissonien). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll;
int main(int c,char**v){ ll X=atoll(v[1]); ll top=2*X; ll R[12]={2,3,5,7,10,30,100,178,300,1000,3000,10000}; int nr=12;
 ll **cnt=malloc(sizeof(ll*)*nr); double **ex=malloc(sizeof(double*)*nr); for(int i=0;i<nr;i++){ cnt[i]=calloc(R[i],sizeof(ll)); ex[i]=calloc(R[i],sizeof(double)); }
 ll sq=(ll)sqrt((double)top)+1; char*b=calloc(sq+1,1); int*P=malloc(sizeof(int)*sq); int np=0;
 for(ll i=2;i<=sq;i++) if(!b[i]){P[np++]=i; for(ll j=i*i;j<=sq;j+=i)b[j]=1;}
 ll SEG=1<<24; char*seg=malloc(SEG); ll m=(ll)sqrt((double)X); while(m*m>X)m--; while((m+1)*(m+1)<=X)m++;
 ll tot=0;
 for(ll lo=X;lo<top;lo+=SEG){ ll L=(lo+SEG<top)?SEG:top-lo; memset(seg,0,L);
  for(int k=0;k<np;k++){ ll p=P[k]; if(p*p>=lo+L)break; ll st=((lo+p-1)/p)*p; if(st<p*p)st=p*p; for(ll j=st;j<lo+L;j+=p) seg[j-lo]=1; }
  for(ll j=0;j<L;j++){ ll n=lo+j; while((m+1)*(m+1)<=n) m++; { double w=1.0/log((double)n); for(int i=0;i<nr;i++) ex[i][m%R[i]]+=w; } if(!seg[j]){ tot++; for(int i=0;i<nr;i++) cnt[i][m%R[i]]++; } } }
 printf("X=%lld premiers=%lld  (r <= X^(1/4) = %.0f)\n   r    ecart relatif max   chi2/(r-1)\n",X,tot,pow((double)X,0.25));
 for(int i=0;i<nr;i++){ double S=0; for(ll bb=0;bb<R[i];bb++) S+=ex[i][bb]; double mx=0, ch=0; for(ll bb=0;bb<R[i];bb++){ double e=ex[i][bb]*tot/S; double d=cnt[i][bb]-e; if(fabs(d)/e>mx)mx=fabs(d)/e; ch+=d*d/e; }
   printf(" %5lld   %.2e          %.2f\n",R[i],mx,ch/(R[i]-1)); }
}

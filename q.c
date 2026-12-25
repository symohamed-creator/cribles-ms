// LISEZMOI : Q(L) = somme_{h<L} (L-h) [S(6h) - S(6h-4) - S(6h+4)], S série singulière des paires ; et test « Brocard équilibré ».
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(){ int L=2000000; int M=6*L+10; int *spf=calloc(M+1,4);
 for(int i=2;i<=M;i++) if(!spf[i]) for(long j=i;j<=M;j+=i) if(!spf[j]) spf[j]=i;
 const long double C2=0.66016181584686957392781211L;
 #define S(n) ({ long double s=2*C2; int m=(n); while(m%2==0)m/=2; while(m>1){int p=spf[m]; while(m%p==0)m/=p; s*=(p-1.0L)/(p-2.0L);} s; })
 long double A=0,B=0; // Q(L)=sum (L-h)D(h) = L*sum D - sum h D, cumulative
 int marks[]={100,1000,10000,100000,500000,1000000,2000000}; int k=0;
 for(int h=1;h<L;h++){ long double d=S(6*h)-S(6*h-4)-S(6*h+4); A+=d; B+=(long double)h*d;
   if(h+1==marks[k]){ long double Lq=h+1; long double Q=Lq*A-B; printf("L=%d Q/L=%.4Lf Q/(LlogL)=%.4Lf Q/L+0.5logL=%.7Lf\n",h+1,Q/Lq,Q/(Lq*logl(Lq)),Q/Lq+0.5L*logl(Lq)); k++;}}
}

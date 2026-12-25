/* coefficients de Fourier (Ramanujan) des poids de Selberg lambda(m) = (sum_{d|m,d<=D} mu(d) ln(D/d)/ln D)^2
   lambda(m) = sum_r beta_r sum_{(a,r)=1} e(am/r) ; beta_r = sum_{q : r|q} c_q / q */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
long g(long a,long b){while(b){long t=a%b;a=b;b=t;}return a;}
int mu(int x){int m=1;for(int p=2;p*p<=x;p++)if(x%p==0){x/=p;if(x%p==0)return 0;m=-m;}if(x>1)m=-m;return m;}
int phi(int x){int r=x;for(int p=2;p*p<=x;p++)if(x%p==0){while(x%p==0)x/=p;r-=r/p;}if(x>1)r-=r/x;return r;}
int main(int c,char**v){int D=atoi(v[1]);long Q=(long)D*D;double*cq=calloc(Q+1,8);double*lam=calloc(D+1,8);
 for(int d=1;d<=D;d++)lam[d]=mu(d)*log((double)D/d)/log((double)D);
 for(int a=1;a<=D;a++)if(lam[a])for(int b=1;b<=D;b++)if(lam[b]){long l=(long)a/g(a,b)*b;cq[l]+=lam[a]*lam[b];}
 double b1=0,mx=0,sabs=0;int rmx=0;
 for(long r=1;r<=Q;r++){double br=0;for(long q=r;q<=Q;q+=r)if(cq[q])br+=cq[q]/q;
  if(r==1)b1=br;else{double t=fabs(br)*phi(r)*log((double)D);if(t>mx){mx=t;rmx=r;} sabs+=fabs(br)*phi(r);} }
 printf("D=%d  beta_1 ln D=%.4f   max_{r>=2} |beta_r| phi(r) ln D=%.4f (r=%d)   sum_{r>=2}|beta_r|phi(r) / beta_1 = %.3f\n",D,b1*log(D),mx,rmx,sabs/b1);
}

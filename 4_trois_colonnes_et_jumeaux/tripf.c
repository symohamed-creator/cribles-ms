/* K(H) = somme sur h1=c1, h2=c2 (mod N) de exp(-(h1^2+h2^2+(h1-h2)^2)/H^2) * S0(0,h1,h2)
   par FFT (long double) sur les indices k (h = c + N k), avec la correction e(pgcd(h1,h2))
   developpee sur les diviseurs d0 : FFT pour d0 <= D0, enumeration directe au-dela.
   usage: tripf N c1 c2 C2 C3 H [D0] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long double LD;
#define CUT 5.5
static LD *twr=0,*twi=0; static long TWN=0;
static void fft(LD*re,LD*im,long n,int inv){
  if(n!=TWN){ TWN=n; twr=realloc(twr,(n/2)*sizeof(LD)); twi=realloc(twi,(n/2)*sizeof(LD));
    for(long j=0;j<n/2;j++){ LD a=2*3.14159265358979323846264338327950288L*j/n; twr[j]=cosl(a); twi[j]=sinl(a); } }
  for(long i=1,j=0;i<n;i++){long b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){LD t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t;}}
  for(long len=2;len<=n;len<<=1){ long h=len/2, st=n/len;
    for(long i=0;i<n;i+=len){
      for(long j=0;j<h;j++){ LD cr=twr[j*st],ci=inv?-twi[j*st]:twi[j*st];
        LD ur=re[i+j],ui=im[i+j],vr=re[i+j+h]*cr-im[i+j+h]*ci,vi=re[i+j+h]*ci+im[i+j+h]*cr;
        re[i+j]=ur+vr;im[i+j]=ui+vi;re[i+j+h]=ur-vr;im[i+j+h]=ui-vi; } } }
  if(inv)for(long i=0;i<n;i++){re[i]/=n;im[i]/=n;}
}
/* somme_{u,v} a1[u] a2[v] a3[u-v+s] */
static LD *zr,*zi,*pr,*pi_; static long ZN=0;
static LD corr3(const double*a1,long n1,const double*a2,long n2,const double*a3,long n3,long s){
  if(n1<=0||n2<=0||n3<=0)return 0;
  if((double)n2*n3<4096.0*8 || n2<32 || n3<32){ LD S=0;
    for(long u=0;u<n1;u++){ if(a1[u]==0)continue; LD c=0; long vlo=u+s-(n3-1); if(vlo<0)vlo=0; long vhi=u+s; if(vhi>n2-1)vhi=n2-1;
      for(long v=vlo;v<=vhi;v++)c+=(LD)a2[v]*a3[u-v+s]; S+=a1[u]*c;} return S; }
  long n=1; while(n<n2+n3)n<<=1;
  if(n>ZN){ZN=n;zr=realloc(zr,n*sizeof(LD));zi=realloc(zi,n*sizeof(LD));pr=realloc(pr,n*sizeof(LD));pi_=realloc(pi_,n*sizeof(LD));}
  for(long i=0;i<n;i++){zr[i]=i<n2?a2[i]:0;zi[i]=i<n3?a3[i]:0;}
  fft(zr,zi,n,0);
  for(long k=0;k<n;k++){ long m=(n-k)&(n-1); LD ar=(zr[k]+zr[m])/2,ai=(zi[k]-zi[m])/2, br=(zi[k]+zi[m])/2,bi=-(zr[k]-zr[m])/2;
    pr[k]=ar*br-ai*bi; pi_[k]=ar*bi+ai*br; }
  fft(pr,pi_,n,1);
  LD S=0; for(long u=0;u<n1;u++){ long w=u+s; if(w>=0&&w<n2+n3-1) S+=a1[u]*pr[w]; }
  return S;
}
static long N; static long invmod(long a,long m){ a%=m; if(a<0)a+=m; long r=m,nr=a,t=0,nt=1; while(nr){long q=r/nr,x=t-q*nt;t=nt;nt=x;x=r-q*nr;r=nr;nr=x;} return t<0?t+m:t; }
/* tableaux sur la classe c : indice i = k+K, h = c + N k */
static void sieve(long c,long K,double*g,double*s,const int*pl,long np){
  long n=2*K+1; long *rem=malloc(n*sizeof(long));
  for(long i=0;i<n;i++){ long h=labs(c+N*(i-K)); g[i]=s[i]=1; rem[i]=h; }
  for(long q=2;q<=N;q++) if(N%q==0){ int pr_=1; for(long d=2;d*d<=q;d++) if(q%d==0)pr_=0; if(!pr_)continue;
    if(c%q==0) for(long i=0;i<n;i++) while(rem[i]&&rem[i]%q==0) rem[i]/=q; }
  for(long j=0;j<np;j++){ long p=pl[j]; if(N%p==0)continue;
    long k0=((-c%p+p)%p)*invmod(N,p)%p; /* c+N k = 0 mod p */
    long i0=((k0+K)%p+p)%p; double x=1.0/p,gg=(1-2*x)/(1-3*x),ss=(p-1.0)/(p-2.0);
    for(long i=i0;i<n;i+=p){ if(rem[i]==0)continue; g[i]*=gg;s[i]*=ss; while(rem[i]%p==0)rem[i]/=p; } }
  for(long i=0;i<n;i++) if(rem[i]>1){ double p=rem[i],x=1.0/p; g[i]*=(1-2*x)/(1-3*x); s[i]*=(p-1.0)/(p-2.0); }
  free(rem);
}
int main(int ac,char**av){ N=atol(av[1]); long c1=atol(av[2]),c2=atol(av[3]); LD C2=strtold(av[4],0),C3=strtold(av[5],0); double H=atof(av[6]); long D0=ac>7?atol(av[7]):20000;
  long c3=c1-c2; long L=(long)(CUT*H); long K=L/N+2; long n=2*K+1;
  long sq=(long)sqrt((double)L+2.0*N*4)+2; char*cp=calloc(sq+1,1); int*pl=malloc((sq+1)*sizeof(int)); long np=0;
  for(long p=2;p<=sq;p++) if(!cp[p]){pl[np++]=p; for(long j=p*p;j<=sq;j+=p)cp[j]=1;}
  double *g[3],*s[3],*w[3],*gw[3],*sw[3]; long cc[3]={c1,c2,c3};
  for(int a=0;a<3;a++){ g[a]=malloc(n*sizeof(double));s[a]=malloc(n*sizeof(double));w[a]=malloc(n*sizeof(double));gw[a]=malloc(n*sizeof(double));sw[a]=malloc(n*sizeof(double));
    sieve(cc[a],K,g[a],s[a],pl,np);
    for(long i=0;i<n;i++){ double h=cc[a]+(double)N*(i-K); double e=h*h/(H*H); w[a][i]=(fabs(h)<=L)?exp(-e):0; gw[a][i]=g[a][i]*w[a][i]; sw[a][i]=s[a][i]*w[a][i]; } }
  /* controle paires */
  for(int a=0;a<3;a++){ LD F=0; for(long i=0;i<n;i++)F+=w[a][i]*(C2*s[a][i]-1); printf("F[%ld]=%.7Lf ",cc[a],F); } printf("\n");
  /* indices : k3 = k1-k2 ; i3 = k3+K = (i1-K)-(i2-K)+K = i1-i2+K => s=K */
  LD Tsub = corr3(sw[0],n,w[1],n,w[2],n,K)+corr3(w[0],n,sw[1],n,w[2],n,K)+corr3(w[0],n,w[1],n,sw[2],n,K);
  LD Tone = corr3(w[0],n,w[1],n,w[2],n,K);
  LD T3=corr3(gw[0],n,gw[1],n,gw[2],n,K);
  fprintf(stderr,"plain done\n");
  /* t(d0) par crible segmente */
  long SEG=1<<20; double*t=malloc(SEG*sizeof(double)); long*rm=malloc(SEG*sizeof(long));
  long sq2=(long)sqrt((double)L)+2; LD Tg=0;
  double *b1=malloc(n*sizeof(double)),*b2=malloc(n*sizeof(double)),*b3=malloc(n*sizeof(double));
  long invtab_ok=1; (void)invtab_ok;
  for(long base=2;base<=L;base+=SEG){ long top=base+SEG-1; if(top>L)top=L; long m=top-base+1;
    for(long i=0;i<m;i++){t[i]=1;rm[i]=base+i;}
    for(long j=0;j<np&&pl[j]<=sq2;j++){ long p=pl[j]; long st=((base+p-1)/p)*p; double x=1.0/p; double tp=(1-x)*(1-3*x)*(1-3*x)/((1-2*x)*(1-2*x)*(1-2*x))-1;
      for(long v=st;v<=top;v+=p){ long i=v-base; if(N%p==0||(v/p)%p==0){t[i]=0;} else t[i]*=tp; while(rm[i]%p==0)rm[i]/=p; } }
    for(long i=0;i<m;i++){ if(t[i]==0)continue; if(rm[i]>1){ double p=rm[i],x=1.0/p; if(N%rm[i]==0){t[i]=0;continue;} t[i]*=(1-x)*(1-3*x)*(1-3*x)/((1-2*x)*(1-2*x)*(1-2*x))-1; }
      long d=base+i; /* points h1 = d*j1 = c1 (N) : indices i1 = k1+K avec c1+N k1 = 0 mod d */
      long Ninv=invmod(N,d); long k1=(( (-c1%d+d)%d) * (__int128)Ninv)%d, k2=(((-c2%d+d)%d)*(__int128)Ninv)%d;
      long i1=((k1+K)%d+d)%d, i2=((k2+K)%d+d)%d; if(i1>=n||i2>=n)continue;
      long m1=(n-1-i1)/d+1, m2=(n-1-i2)/d+1;
      /* i3 = i1-i2+K + d*(u-v) : a3[w] = gw3[r3 + d w], w=u-v+s */
      long i3_0=i1-i2+K; long r3=((i3_0%d)+d)%d; long s_=(i3_0-r3)/d; if(r3>=n)continue; long m3=(n-1-r3)/d+1;
      if(d<=D0){ for(long u=0;u<m1;u++)b1[u]=gw[0][i1+d*u]; for(long v=0;v<m2;v++)b2[v]=gw[1][i2+d*v]; for(long q=0;q<m3;q++)b3[q]=gw[2][r3+d*q];
        Tg+=t[i]*corr3(b1,m1,b2,m2,b3,m3,s_); }
      else { LD S=0; for(long u=0;u<m1;u++){ double x1=gw[0][i1+d*u]; if(x1==0)continue; for(long v=0;v<m2;v++){ long q=u-v+s_; if(q<0||q>=m3)continue; S+=(LD)x1*gw[1][i2+d*v]*gw[2][r3+d*q]; } } Tg+=t[i]*S; }
    }
  }
  LD Kv=C3*(T3+Tg)-C2*Tsub+2*Tone;
  printf("H=%.0f K=%.8Lf  (T3=%.6Le Tg=%.6Le)\n",H,Kv,T3,Tg);
}

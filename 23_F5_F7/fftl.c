// K(u,v ; h) exact dans F_l[T], gardien P = T^2 - c (c non residu), gardiens lineaires G = T^l - T.
// h_i = G k_i, deg k_i < D = h - l. Transformees de Fourier sur (Z/l)^D en long double.
// usage : ./fftl l c D  -> imprime la matrice K(u,v), u,v codes a + l b de F_{l^2} = F_l[i], i^2 = c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef long double R; typedef long double complex Cx;
static int L_,CC,D,N; static int pw[40];
static void dig(int a,int*c,int n){for(int i=0;i<n;i++){c[i]=a%L_;a/=L_;}}
static int und(int*c,int n){int r=0;for(int i=n-1;i>=0;i--)r=r*L_+c[i];return r;}
static int pmul(int a,int na,int b,int nb){int ca[40]={0},cb[40]={0},cc[80]={0};dig(a,ca,na);dig(b,cb,nb);
  for(int i=0;i<na;i++)if(ca[i])for(int j=0;j<nb;j++)cc[i+j]=(cc[i+j]+ca[i]*cb[j])%L_;return und(cc,na+nb-1);}
static int degp(int a){int d=-1;for(int i=0;a;i++){if(a%L_)d=i;a/=L_;}return d;}
static int fmul(int x,int y){int a=x%L_,b=x/L_,c=y%L_,d=y/L_; int re=((a*c+CC*b*d)%L_+L_)%L_, im=((a*d+b*c)%L_+L_)%L_; return re+L_*im;}
static int resP(int k,int Gi){ // k(i) * G(i)
  int c[40]={0};dig(k,c,D); int x=0, p=1; // p = i^n
  for(int n=0;n<D;n++){ int t=fmul(p,c[n]%L_ + 0); // c[n] scalaire
     int a=(x%L_+t%L_)%L_, b=(x/L_+t/L_)%L_; x=a+L_*b; p=fmul(p,0+L_*1); }
  return fmul(x,Gi);}
static Cx W[16];
static void fftl(Cx*x,int n){ int M=pw[n]; Cx tmp[16];
  for(int ax=0;ax<n;ax++){int s=pw[ax];
    for(int base=0;base<M;base++){ if((base/s)%L_) continue;
      for(int j=0;j<L_;j++){Cx acc=0; for(int t=0;t<L_;t++) acc+=W[(j*t)%L_]*x[base+t*s]; tmp[j]=acc;}
      for(int j=0;j<L_;j++) x[base+j*s]=tmp[j]; }}}
static int negi(int k,int n){int c[40];dig(k,c,n);for(int i=0;i<n;i++)c[i]=(L_-c[i])%L_;return und(c,n);}
int main(int ac,char**av){L_=atoi(av[1]);CC=atoi(av[2]);D=atoi(av[3]);pw[0]=1;for(int i=1;i<40;i++)pw[i]=pw[i-1]*L_;N=pw[D];
  for(int j=0;j<L_;j++) W[j]=cosl(2*3.14159265358979323846264338327950288L*j/L_)-I*sinl(2*3.14159265358979323846264338327950288L*j/L_);
  int Q2=L_*L_; // taille de F_{l^2}
  R*Lf=malloc(N*sizeof(R)),*S2=malloc(N*sizeof(R)),*Wd=malloc(N*sizeof(R)); char*bad=calloc(N,1);
  for(int k=0;k<N;k++){Lf[k]=1;S2[k]=1;Wd[k]=1;}
  char*comp=calloc(pw[D],1);
  for(int e1=1;e1<D;e1++)for(int c1=0;c1<pw[e1];c1++){int f1=c1+pw[e1];
     for(int e2=e1;e1+e2<D;e2++)for(int c2=0;c2<pw[e2];c2++){int f2=c2+pw[e2]; comp[pmul(f1,e1+1,f2,e2+1)]=1;}}
  int Pc=((L_-CC)%L_)+pw[2]; // T^2 - c
  for(int e=1;e<D;e++)for(int c=0;c<pw[e];c++){int p=c+pw[e]; if(comp[p])continue;
     int gard=(e==1)||(p==Pc); R n=powl(L_,e); R a=(n-2)/(n-3), b=(n-1)/(n-3), s2=(n-1)/(n-2);
     if(!gard) for(int m=1;m<pw[D-e];m++){int k=pmul(p,e+1,m,D-e); Lf[k]*=a; S2[k]*=s2; }
     for(int m=0;m<pw[D-e];m++){ int md=degp(m); if(md<0)continue; int cm[40]={0};dig(m,cm,D); if(cm[md]!=1)continue; int k=pmul(p,e+1,m,md+1);
        if(gard) bad[k]=1; else Wd[k]*=(b/(a*a*a)-1); }
     if(2*e<D){int p2=pmul(p,e+1,p,e+1); for(int m=0;m<pw[D-2*e];m++){int md=degp(m); if(md<0)continue; int cm[40]={0};dig(m,cm,D); if(cm[md]!=1)continue; bad[pmul(p2,2*e+1,m,md+1)]=1;}}
  }
  long double lC3=0,lC2=0; for(int d=2;d<120;d++){long double Ic=0; for(int e=1;e<=d;e++) if(d%e==0){int mm=d/e,mu=1,x=e;for(int p=2;p<=x;p++)if(x%p==0){x/=p;if(x%p==0){mu=0;break;}mu=-mu;} Ic+=mu*powl(L_,mm);} Ic/=d; if(d==2)Ic-=1;
     long double n=powl(L_,d); if(n>1e300L)break; lC3+=Ic*(log1pl(-3/n)-3*log1pl(-1/n)); lC2+=Ic*(log1pl(-2/n)-2*log1pl(-1/n)); }
  R C3=expl(lC3),C2=expl(lC2);
  // G(i) = i^l - i
  int ip=1; for(int t=0;t<L_;t++) ip=fmul(ip,L_*1); int Gi=((ip%L_-0+L_)%L_)+L_*(((ip/L_)-1+L_)%L_);
  int*res=malloc(N*sizeof(int)); for(int k=0;k<N;k++)res[k]=resP(k,Gi);
  int NC=Q2; R*K3=calloc(NC*NC,sizeof(R));
  Cx*buf=malloc((long)(NC+1)*N*sizeof(Cx)); int nd=0;
  for(int d=1;d<N;d++){ int e=degp(d); int cd[40]={0};dig(d,cd,D); if(cd[e]!=1)continue; if(bad[d])continue; if(e>=D)continue;
     int Dp=D-e, Np=pw[Dp]; R wd=(d==1)?1:Wd[d]; nd++;
     int*idx=malloc(Np*sizeof(int)); for(int m=0;m<Np;m++) idx[m]=(m==0)?0:pmul(d,e+1,m,Dp);
     Cx*Hh=buf; for(int m=0;m<Np;m++) Hh[m]=(m==0)?0:Lf[idx[m]]; fftl(Hh,Dp);
     Cx**F=malloc(NC*sizeof(Cx*)); for(int u=1;u<NC;u++){F[u]=buf+(long)u*Np; for(int m=0;m<Np;m++) F[u][m]=(m!=0&&res[idx[m]]==u)?Lf[idx[m]]:0; fftl(F[u],Dp);}
     int*ng=malloc(Np*sizeof(int)); for(int x=0;x<Np;x++) ng[x]=negi(x,Dp);
     for(int u=1;u<NC;u++)for(int v=1;v<NC;v++){ Cx s=0; for(int x=0;x<Np;x++) s+=Hh[x]*F[u][x]*F[v][ng[x]]; K3[u*NC+v]+=wd*creall(s)/Np; }
     free(idx);free(ng);free(F);}
  R*su=calloc(NC,sizeof(R)); long*cu=calloc(NC,sizeof(long)); for(int k=1;k<N;k++){su[res[k]]+=C2*S2[k];cu[res[k]]++;}
  printf("l %d c %d D %d h %d C3 %.12Lf C2 %.12Lf nd %d\n",L_,CC,D,D+L_,C3,C2,nd);
  for(int u=0;u<NC;u++){for(int v=0;v<NC;v++){ R val=0; if(u&&v){ int w=((v%L_-u%L_+L_)%L_)+L_*((v/L_-u/L_+L_)%L_);
      long cnt=cu[u]*cu[v]-(u==v?cu[u]:0); R t=su[u]*cu[v]+su[v]*cu[u]; if(u==v)t-=2*su[u]; t+=(R)pw[D-2]*su[w];
      val=C3*K3[u*NC+v]-t+2*cnt; } printf("%.10Le ",val);} printf("\n");}
}

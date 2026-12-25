#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
// Test "chaque classe vs somme des classes", blocs fixes vs fenetres glissantes.
// Fenetre [x/2,x]. Comptage pi (nombre de premiers). Tendance : densite theorique H/(phi ln u).
// Pour chaque module q (1, 30, 210) et chaque classe reduite a : variance des blocs fixes (origine 0) et des fenetres
// glissantes (pas 1000), rapport var/moy, constante c = ln(phi x/H) - rapport ln x. Puis Delta_a = c(q,a)-c(1),
// Delta_moy = moyenne des Delta_a, et Delta_somme (variance sommee sur les classes / moyenne sommee).
int main(int argc,char**argv){
  long lo=atol(argv[1]),hi=atol(argv[2]); long x=hi; long H0=1000; long nb=(hi-lo)/H0;
  int Q[3]={1,30,210}; int PHI[3]={1,8,48};
  // comptes par bloc de 1000 : classe mod 210 (48 classes) suffit pour tout reconstruire (30 | 210)
  int cls210[210]; int nc=0; for(int r=0;r<210;r++){ int g=1; for(int p=2;p<=7;p++) if(r%p==0&&(p==2||p==3||p==5||p==7)) g=0; cls210[r]= g? nc++ : -1; }
  uint16_t*C=calloc((size_t)nb*48,sizeof(uint16_t)); float*Wt=calloc((size_t)nb*48,sizeof(float));
  long R=(long)sqrt((double)hi)+1; unsigned char*sm=calloc(R+1,1); long np=0;
  for(long i=2;i<=R;i++){ if(!sm[i]){np++; for(long j=i*i;j<=R;j+=i) sm[j]=1;} }
  long*pr=malloc(np*sizeof(long)); np=0; for(long i=3;i<=R;i++) if(!sm[i]) pr[np++]=i;
  long SEG=1L<<23; unsigned char*seg=malloc(SEG);
  for(long base=lo;base<hi;base+=2*SEG){ long top=base+2*SEG; if(top>hi) top=hi; long b=base&~1L; memset(seg,0,SEG); long len=(top-b+1)/2;
    for(long i=0;i<np;i++){ long p=pr[i]; if(p*p>top) break; long st=((b+p-1)/p)*p; if(st<p*p) st=p*p; if(st%2==0) st+=p; for(long v=st;v<top;v+=2*p) seg[(v-b)/2]=1; }
    for(long k=0;k<len;k++){ long v=b+2*k+1; if(v<lo||v>=hi||v<11||seg[k]) continue; int c=cls210[v%210]; if(c>=0){ C[((v-lo)/H0)*48+c]++; Wt[((v-lo)/H0)*48+c]+=log((double)v);} } }
  // puissances de premiers (fonction de von Mangoldt) : p^k dans [lo,hi), p impair
  for(long i=0;i<np;i++){ long p=pr[i]; double pk=(double)p*p; for(long e=2; pk<hi; e++, pk*=p){ if(pk>=lo){ long v=(long)pk; int c=cls210[v%210]; if(c>=0) Wt[((v-lo)/H0)*48+c]+=log((double)p);} } }
  double xm=0.5*(lo+hi); double L=log(xm);
  printf("lo;hi;H;comptage;mode;module;classe;moyenne;variance;rapport;c\n");
  long Hs[2]={10000,100000};
  for(int h=0;h<2;h++){ long H=Hs[h]; long m=H/H0;
    for(int qi=0;qi<3;qi++){ int q=Q[qi],phi=PHI[qi];
      for(int wg=0;wg<2;wg++){ double SV[2]={0,0},SM[2]={0,0};
      for(int a=0;a<q;a++){ int ok=1; for(int p=2;p<=7;p++) if((p==2||p==3||p==5||p==7)&&q%p==0&&a%p==0) ok=0; if(!ok) continue;
        // classes mod 210 incluses dans la classe a mod q
        int inc[48]; int ni=0; for(int r=0;r<210;r++) if(cls210[r]>=0 && r%q==a%q) inc[ni++]=cls210[r];
        // serie des comptes par bloc de 1000
        double*s=malloc(nb*sizeof(double)); for(long k=0;k<nb;k++){ double t=0; for(int i=0;i<ni;i++) t+= wg? Wt[k*48+inc[i]] : C[k*48+inc[i]]; s[k]=t; }
        for(int mode=0;mode<2;mode++){ long step= mode? 1: m; // mode 0 fixe, 1 glissant pas 1000
          double sum=0,sq=0; long cnt=0; double rm=0; long n=0;
          // premier passage : moyenne des residus
          for(long k=0;k+m<=nb;k+=step){ double c=0; for(long j=0;j<m;j++) c+=s[k+j]; double mid=lo+(k+m/2.0)*H0; double e= wg? (double)H/phi : (double)H/(phi*log(mid)); rm+=c-e; n++; }
          rm/=n;
          for(long k=0;k+m<=nb;k+=step){ double c=0; for(long j=0;j<m;j++) c+=s[k+j]; double mid=lo+(k+m/2.0)*H0; double e= wg? (double)H/phi : (double)H/(phi*log(mid)); double d=c-e-rm; sum+=c; sq+=d*d; cnt++; }
          double mean=sum/cnt,var=sq/cnt; double ratio=var/mean; double cst= wg? log((double)phi*xm/H)-ratio : log((double)phi*xm/H)-ratio*L;  /* denominateur uniforme : moyenne empirique */
          SV[mode]+=var; SM[mode]+=mean;
          printf("%ld;%ld;%ld;%s;%s;%d;%d;%.3f;%.3f;%.4f;%.4f\n",lo,hi,H,wg?"psi":"pi",mode?"glissant":"fixe",q,a,mean,var,ratio,cst); }
        free(s);}
      for(int mode=0;mode<2;mode++){ double ratio=SV[mode]/SM[mode]; double cst= wg? log((double)phi*xm/H)-ratio : log((double)phi*xm/H)-ratio*L;  /* somme des variances / somme des moyennes, pi et psi */
        printf("%ld;%ld;%ld;%s;%s;%d;somme;%.3f;%.3f;%.4f;%.4f\n",lo,hi,H,wg?"psi":"pi",mode?"glissant":"fixe",q,SM[mode],SV[mode],ratio,cst); }
      } } }
  return 0;}

// Course des colonnes du MS-30 pour les couples (p, p+h) : jumeaux h=2 (11,17,29), cousins h=4 (7,13,19), Sophie Germain (11,23,29)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint8_t*c; 
#define ISP(n) ((n)==2 || (((n)&1) && !(c[(n)>>4]>>(((n)>>1)&7)&1)))
int main(int ac,char**av){ uint64_t N=strtoull(av[1],0,10); c=calloc((2*N+2)/16+2,1);
 for(uint64_t p=3;p*p<=2*N+1;p+=2) if(!(c[p>>4]>>((p>>1)&7)&1)) for(uint64_t m=p*p;m<=2*N+1;m+=2*p) c[m>>4]|=1<<((m>>1)&7);
 c[0]|=1; // 1 n'est pas premier
 long tw[30]={0},co[30]={0},sg[30]={0};
 long lead_tw=0,lead_co=0,lead_sg=0,samples=0;
 FILE*f=fopen("course.txt","w");
 uint64_t step=100000, next=step;
 for(uint64_t p=7;p<=N;p+=2){
   if(ISP(p)){ int r=p%30;
     if(ISP(p+2)) tw[r]++;
     if(ISP(p+4)) co[r]++;
     if(ISP(2*p+1)) sg[r]++; }
   if(p+1>=next){ samples++;
     // ecart : colonne sans carre voisin moins moyenne des deux autres
     double dtw=tw[11]-(tw[17]+tw[29])/2.0, dco=co[7]-(co[13]+co[19])/2.0;
     if(dtw>0) lead_tw++; if(dco>0) lead_co++;
     double dsg=(sg[11]+sg[23]+sg[29])/3.0; if(sg[11]>dsg) lead_sg++;
     if(samples%1000==0 || next==step*10 || next==step*100) fprintf(f,"%llu %ld %ld %ld %ld %ld %ld %ld %ld %ld\n",(unsigned long long)next,tw[11],tw[17],tw[29],co[7],co[13],co[19],sg[11],sg[23],sg[29]);
     next+=step; }
 }
 fclose(f);
 printf("N=%llu\njumeaux 11:%ld 17:%ld 29:%ld  part ou 11 mene %.4f\ncousins 7:%ld 13:%ld 19:%ld part ou 7 mene %.4f\nSG 11:%ld 23:%ld 29:%ld part ou 11 > moyenne %.4f\n",(unsigned long long)N,tw[11],tw[17],tw[29],(double)lead_tw/samples,co[7],co[13],co[19],(double)lead_co/samples,sg[11],sg[23],sg[29],(double)lead_sg/samples);
}

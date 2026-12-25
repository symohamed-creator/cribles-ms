#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#define D 24
static inline uint64_t clmul(uint64_t a,uint64_t b){uint64_t r=0;while(b){if(b&1)r^=a;a<<=1;b>>=1;}return r;}
int main(){
  uint64_t N=1ULL<<(D+1);
  unsigned char*comp=calloc(N,1);
  for(int d=1;d<=D/2;d++){
    for(uint64_t f=1ULL<<d;f<(2ULL<<d);f++){
      if(comp[f])continue;
      for(int e=d;e<=D-d;e++)for(uint64_t g=1ULL<<e;g<(2ULL<<e);g++) comp[clmul(f,g)]=1;
    }
  }
  FILE*o=fopen("comp2.bin","wb");fwrite(comp,1,N,o);fclose(o);return 0;
}
